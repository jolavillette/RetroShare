/*******************************************************************************
 * retroshare-gui/src/gui/gxschannels/GxsChannelPostsModel.cpp                 *
 *                                                                             *
 * Copyright 2020 by Cyril Soler <csoler@users.sourceforge.net>                *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify        *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,             *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of              *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the                *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/

#include <QApplication>
#include <QFontMetrics>
#include <QModelIndex>
#include <QIcon>
#include <QTimer>
#include <QPointer>

#include <chrono>
#include <memory>
#include <set>
#include <thread>

#include "retroshare/rsgxsflags.h"
#include "retroshare/rsexpr.h"

#include "gui/common/FilesDefs.h"
#include "util/qtthreadsutils.h"
#include "util/HandleRichText.h"
#include "util/DateTime.h"

#include "PostedPostsModel.h"
#include "PostedItem.h" // for Q_DECLARE_METATYPE(RsPostedPost)

//#define DEBUG_CHANNEL_MODEL

Q_DECLARE_METATYPE(RsMsgMetaData)

const uint32_t RsPostedPostsModel::DEFAULT_DISPLAYED_NB_POSTS = 10;

std::ostream& operator<<(std::ostream& o, const QModelIndex& i);// defined elsewhere

RsPostedPostsModel::RsPostedPostsModel(int default_chunk_size, QObject *parent)
    : QAbstractItemModel(parent), mTreeMode(TREE_MODE_PLAIN), mWindowRequestId(0), mLoadPending(false), mRefreshInFlight(false)
{
    mDefaultDisplayedNbPosts = default_chunk_size;
    mSortingStrategy = SORT_NEW_SCORE;

    // Single-post events come in bursts (one per post after a "mark all as
    // read" on a large board, or after a sync): refresh their posts together,
    // at most once per interval.
    mRefreshTimer = new QTimer(this);
    mRefreshTimer->setSingleShot(true);
    mRefreshTimer->setInterval(200);
    connect(mRefreshTimer, &QTimer::timeout, this, &RsPostedPostsModel::refreshPendingPosts);

    initEmptyHierarchy();

	mEventHandlerId = 0;

	// Needs to be asynced because this function is called by another thread!

	rsEvents->registerEventsHandler( [this](std::shared_ptr<const RsEvent> event)
    {
        RsQThreadUtils::postToObject([=](){ handleEvent_main_thread(event); }, this );
    }, mEventHandlerId, RsEventType::GXS_POSTED);
}

RsPostedPostsModel::~RsPostedPostsModel()
{
    rsEvents->unregisterEventsHandler(mEventHandlerId);
}

void RsPostedPostsModel::handleEvent_main_thread(std::shared_ptr<const RsEvent> event)
{
	const RsGxsPostedEvent *e = dynamic_cast<const RsGxsPostedEvent*>(event.get());

	if(!e)
		return;

	switch(e->mPostedEventCode)
	{
		case RsPostedEventCode::UPDATED_MESSAGE:
		case RsPostedEventCode::READ_STATUS_CHANGED:
		case RsPostedEventCode::MESSAGE_VOTES_UPDATED:
		case RsPostedEventCode::NEW_MESSAGE:
		{
			// Batched read-status change ("mark all as read", possibly issued by
			// another frontend such as the webUI): the event carries the affected
			// message ids and their new state, so update the flags locally
			// instead of re-reading the posts from the database.
			if( e->mPostedEventCode == RsPostedEventCode::READ_STATUS_CHANGED
			        && !e->mPostedMsgIds.empty() )
			{
				if(e->mPostedGroupId != mPostedGroup.mMeta.mGroupId)
					return;

				const std::set<RsGxsMessageId> ids(e->mPostedMsgIds.begin(),e->mPostedMsgIds.end());

				auto set_status = [e](RsMsgMetaData& meta)
				{
					if(e->mPostedMsgsRead)
						meta.mMsgStatus &= ~(GXS_SERV::GXS_MSG_STATUS_GUI_UNREAD | GXS_SERV::GXS_MSG_STATUS_GUI_NEW);
					else
						meta.mMsgStatus |= GXS_SERV::GXS_MSG_STATUS_GUI_UNREAD;
				};

				for(uint32_t i=0;i<mPosts.size();++i)
					if(ids.count(mPosts[i].mMeta.mMsgId))
						set_status(mPosts[i].mMeta);

				for(auto& it:mPostContents)
					if(ids.count(it.first))
						set_status(it.second.mMeta);

				update();
				return;
			}

			// Do not start one thread per event: the events of a burst (e.g. one
			// MESSAGE_VOTES_UPDATED per post after a "mark all as read" on a
			// board of thousands of posts) each blocked a thread on the
			// database, until the process ran out of threads and aborted
			// ("thread constructor failed: Resource temporarily unavailable").
			// Collect the ids and re-read them all in one request instead.

			if(e->mPostedGroupId != mPostedGroup.mMeta.mGroupId || e->mPostedMsgId.isNull())
				return;

			if(mPendingRefreshGroupId != e->mPostedGroupId)
			{
				mPendingRefreshIds.clear();
				mPendingRefreshGroupId = e->mPostedGroupId;
			}

			mPendingRefreshIds.insert(e->mPostedMsgId);

			// Not restarted by every event, so a steady flow still gets refreshed.
			if(!mRefreshTimer->isActive())
				mRefreshTimer->start();
		}
		default:
		break;
	}
}

void RsPostedPostsModel::refreshPendingPosts()
{
	if(mPendingRefreshIds.empty())
		return;

	// One batch at a time: two batches holding the same post could finish
	// out of order and leave the older read on screen. The ids keep piling up
	// meanwhile, and the batch in flight restarts the timer when it is done.
	if(mRefreshInFlight)
		return;

	if(mPendingRefreshGroupId != mPostedGroup.mMeta.mGroupId)
	{
		mPendingRefreshIds.clear();	// the board was switched meanwhile
		return;
	}

	// Only the posts of the displayed (and next) window hold their content,
	// so only those need a full read. The others are metadata only: re-read
	// a few by id, but a large burst (e.g. "mark all as read") through the
	// post summaries, instead of reading every image of the board.

	static const size_t MAX_FULL_READS_FOR_METAS = 50;

	auto* contentIds = new std::set<RsGxsMessageId>();
	auto* metaIds = new std::set<RsGxsMessageId>();

	for(const auto& id:mPendingRefreshIds)
		if(mPostContents.count(id))
			contentIds->insert(id);
		else if(mPostIndex.count(id))
			metaIds->insert(id);

	mPendingRefreshIds.clear();

	if(metaIds->size() <= MAX_FULL_READS_FOR_METAS)
	{
		contentIds->insert(metaIds->begin(), metaIds->end());
		metaIds->clear();
	}

	if(contentIds->empty() && metaIds->empty())
	{
		delete contentIds;
		delete metaIds;
		return;
	}

	mRefreshInFlight = true;

	// `this` is used on the GUI thread only, once `self` shows the model is alive.
	QPointer<RsPostedPostsModel> self(this);

	// The id sets are handed over through pointers: the lambda capture would
	// otherwise deep copy them.
	RsThread::async([this, self, grpId=mPendingRefreshGroupId, contentIds, metaIds]()
	{
		// 1 - get message data from p3Posted

		auto posts = std::make_shared<std::vector<RsPostedPost> >();

		if(!contentIds->empty())
		{
			std::vector<RsGxsComment> comments;
			std::vector<RsGxsVote>    votes;

			if(!rsPosted->getBoardContent(grpId, *contentIds, *posts, comments, votes))
				RS_ERR("failed to retrieve ", contentIds->size(), " updated posts of board ", grpId);
		}

		auto metaPosts = std::make_shared<std::vector<RsPostedPost> >();

		if(!metaIds->empty())
		{
			std::vector<RsMsgMetaData> metas;

			if(rsPosted->getBoardPostSummaries(grpId, metas))
			{
				rstime_t now = time(nullptr);

				for(auto& meta:metas)
					if(metaIds->count(meta.mMsgId))
					{
						RsPostedPost post;
						post.mMeta = std::move(meta);
						post.calculateScores(now);
						metaPosts->push_back(std::move(post));
					}
			}
			else
				RS_ERR("failed to retrieve the post summaries of board ", grpId);
		}

		delete contentIds;
		delete metaIds;

		// 2 - update the model in the UI thread. Always go there, even with
		// nothing read, to end the batch.

		RsQThreadUtils::postToObject( [posts,metaPosts,grpId,self,this]()
		{
			if(!self) return;

			mRefreshInFlight = false;

			// Events that came in while this batch was read.
			if(!mPendingRefreshIds.empty() && !mRefreshTimer->isActive())
				mRefreshTimer->start();

			if(grpId != mPostedGroup.mMeta.mGroupId)
				return;

			bool changed = false;

			// Under "Top" and "Hot" the posts are in the order of their votes,
			// which the board counts in a background pass: a post whose votes
			// changed may have to move.
			bool votes_changed = false;

			auto votes_differ = [](const RsPostedPost& a, const RsPostedPost& b)
			{
				return a.mUpVotes != b.mUpVotes || a.mDownVotes != b.mDownVotes;
			};

			for(auto& post:*posts)
			{
				auto it = mPostIndex.find(post.mMeta.mMsgId);

				if(it == mPostIndex.end())
					continue;

				// mPosts keeps the metadata only, the content goes to the cache.

				if(mPostContents.count(post.mMeta.mMsgId))
					mPostContents[post.mMeta.mMsgId] = post;

				RsPostedPost& p(mPosts[it->second]);
				votes_changed = votes_changed || votes_differ(p, post);
				p = post;
				p.mImage.clear();
				p.mLink.clear();
				p.mNotes.clear();

				changed = true;
			}

			for(auto& post:*metaPosts)
			{
				auto it = mPostIndex.find(post.mMeta.mMsgId);

				if(it == mPostIndex.end())
					continue;

				// The post may have entered the content cache since this batch
				// was built: refresh its metadata there too, keep its content.
				auto cit = mPostContents.find(post.mMeta.mMsgId);

				if(cit != mPostContents.end())
					setPostMetadata(cit->second, post);

				votes_changed = votes_changed || votes_differ(mPosts[it->second], post);
				mPosts[it->second] = std::move(post);
				changed = true;
			}

			// One model refresh for the whole batch.

			if(votes_changed && (mSortingStrategy == SORT_TOP_SCORE || mSortingStrategy == SORT_HOT_SCORE))
				setSortingStrategy(mSortingStrategy);	// sorts again, keeps the search and the page shown
			else if(changed)
			{
				preMods();
				postMods();
			}
		},qApp);
	});
}

void RsPostedPostsModel::initEmptyHierarchy()
{
    beginResetModel();

    mPosts.clear();
    mPostIndex.clear();
    mFilteredPosts.clear();
    mFilterStrings.clear();
    mDisplayedPosts.clear();
    mPostContents.clear();
    mDisplayedNbPosts = mDefaultDisplayedNbPosts;
    mDisplayedStartIndex = 0;
    ++mWindowRequestId;	// drop any fetch still in flight
    mLoadPending = false;

    endResetModel();
}

void RsPostedPostsModel::rebuildPostIndex()
{
    mPostIndex.clear();

    for(uint32_t i=0;i<mPosts.size();++i)
        mPostIndex[mPosts[i].mMeta.mMsgId] = i;
}

const RsPostedPost *RsPostedPostsModel::findPost(const RsGxsMessageId& id) const
{
    auto it = mPostIndex.find(id);

    return (it == mPostIndex.end())? nullptr : &mPosts[it->second];
}

const RsPostedPost& RsPostedPostsModel::displayedPost(uint32_t row) const
{
    static const RsPostedPost empty_post;

    if(row >= mDisplayedPosts.size())
        return empty_post;

    const RsGxsMessageId& id(mDisplayedPosts[row]);

    // The content entry carries the metadata too, kept in sync by the event
    // handlers. Without content (fetch failed), show what the metadata has.

    auto it = mPostContents.find(id);

    if(it != mPostContents.end())
        return it->second;

    const RsPostedPost *meta = findPost(id);

    return meta? *meta : empty_post;
}

std::vector<RsGxsMessageId> RsPostedPostsModel::windowIds(uint32_t start, uint32_t nb) const
{
    std::vector<RsGxsMessageId> ids;

    for(uint32_t i=start;i<start+nb && i<mFilteredPosts.size();++i)
        ids.push_back(mPosts[mFilteredPosts[i]].mMeta.mMsgId);

    return ids;
}

void RsPostedPostsModel::updateDisplayedWindow()
{
    uint32_t request_id = ++mWindowRequestId;

    std::vector<RsGxsMessageId> ids = windowIds(mDisplayedStartIndex, mDisplayedNbPosts);
    std::set<RsGxsMessageId> missing;

    for(const auto& id:ids)
        if(!mPostContents.count(id))
            missing.insert(id);

    if(missing.empty())
    {
        commitDisplayedWindow(ids);
        prefetchNextWindow();
        return;
    }

    // Fetch the content of the new window, then switch the view to it. Until
    // then the view keeps showing the previous window, which stays consistent
    // since rows are looked up by message id.

    RsGxsGroupId grpId = mPostedGroup.mMeta.mGroupId;

    // `this` is used on the GUI thread only, once `self` shows the model is alive.
    QPointer<RsPostedPostsModel> self(this);

    RsThread::async([this, self, grpId, missing, ids, request_id]()
    {
        auto posts = std::make_shared<std::vector<RsPostedPost> >();
        std::vector<RsGxsComment> comments;
        std::vector<RsGxsVote>    votes;

        if(!rsPosted->getBoardContent(grpId, missing, *posts, comments, votes))
            RS_ERR("failed to retrieve the content of ", missing.size(), " posts of board ", grpId);

        RsQThreadUtils::postToObject( [this, self, grpId, posts, ids, request_id]()
        {
            if(!self) return;

            if(request_id != mWindowRequestId || grpId != mPostedGroup.mMeta.mGroupId)
                return;	// the window changed again meanwhile

            for(auto& p:*posts)
                storePostContent(p);

            commitDisplayedWindow(ids);
            prefetchNextWindow();
        }, qApp );
    });
}

void RsPostedPostsModel::commitDisplayedWindow(const std::vector<RsGxsMessageId>& ids)
{
    beginResetModel();

    mDisplayedPosts = ids;

    // Only keep the content of the displayed window and of the next one, so
    // that browsing a large board does not end up holding all its images.

    std::set<RsGxsMessageId> keep(ids.begin(), ids.end());

    for(const auto& id:windowIds(mDisplayedStartIndex + mDisplayedNbPosts, mDefaultDisplayedNbPosts))
        keep.insert(id);

    for(auto it=mPostContents.begin();it!=mPostContents.end();)
        if(keep.count(it->first))
            ++it;
        else
            it = mPostContents.erase(it);

    endResetModel();

    if(mLoadPending)
    {
        mLoadPending = false;
        emit boardPostsLoaded();
    }
    else
        emit displayedPostsChanged();
}

void RsPostedPostsModel::prefetchNextWindow()
{
    std::set<RsGxsMessageId> missing;

    for(const auto& id:windowIds(mDisplayedStartIndex + mDisplayedNbPosts, mDefaultDisplayedNbPosts))
        if(!mPostContents.count(id))
            missing.insert(id);

    if(missing.empty())
        return;

    uint32_t request_id = mWindowRequestId;
    RsGxsGroupId grpId = mPostedGroup.mMeta.mGroupId;

    // `this` is used on the GUI thread only, once `self` shows the model is alive.
    QPointer<RsPostedPostsModel> self(this);

    RsThread::async([this, self, grpId, missing, request_id]()
    {
        auto posts = std::make_shared<std::vector<RsPostedPost> >();
        std::vector<RsGxsComment> comments;
        std::vector<RsGxsVote>    votes;

        if(!rsPosted->getBoardContent(grpId, missing, *posts, comments, votes))
            return;

        RsQThreadUtils::postToObject( [this, self, grpId, posts, request_id]()
        {
            if(!self) return;

            if(request_id != mWindowRequestId || grpId != mPostedGroup.mMeta.mGroupId)
                return;

            for(auto& p:*posts)
                storePostContent(p);
        }, qApp );
    });
}

void RsPostedPostsModel::storePostContent(RsPostedPost& post)
{
    // The content was read before this point, while mPosts may have been
    // refreshed since (votes, read status): keep the newer metadata and
    // scores from mPosts and only take the content from the read.

    const RsPostedPost *meta = findPost(post.mMeta.mMsgId);

    if(meta)
        setPostMetadata(post, *meta);

    mPostContents[post.mMeta.mMsgId] = std::move(post);
}

void RsPostedPostsModel::setPostMetadata(RsPostedPost& cached, const RsPostedPost& meta)
{
    // Everything but the content (image, link, notes), which the metadata
    // entries of mPosts do not carry.

    RsPostedPost full(meta);
    full.mImage = std::move(cached.mImage);
    full.mLink  = std::move(cached.mLink);
    full.mNotes = std::move(cached.mNotes);
    cached = std::move(full);
}

void RsPostedPostsModel::preMods()
{
	emit layoutAboutToBeChanged();
}
void RsPostedPostsModel::postMods()
{
	update();
	emit layoutChanged();
}
void RsPostedPostsModel::update()
{
    if(!mDisplayedPosts.empty())
        emit dataChanged(index(0,0), index((int)mDisplayedPosts.size()-1,0));
}
void RsPostedPostsModel::triggerRedraw()
{
	preMods();
	postMods();
}

void RsPostedPostsModel::setFilter(const QStringList& strings, uint32_t& count)
{
	mFilterStrings = strings;
	computeFilteredPosts();

	count = mFilteredPosts.size();

	mDisplayedStartIndex = 0;
    mDisplayedNbPosts = std::min(count,mDefaultDisplayedNbPosts) ;

	std::cerr << "After filtering: " << count << " posts remain." << std::endl;

	updateDisplayedWindow();
}

void RsPostedPostsModel::computeFilteredPosts()
{
	const QStringList& strings(mFilterStrings);

	mFilteredPosts.clear();

	if(strings.empty())
	{
		for(int i=0;i<(int)(mPosts.size());++i)
			mFilteredPosts.push_back(i);
	}
	else
	{
		for(int i=0;i<static_cast<int>(mPosts.size());++i)
		{
			bool passes_strings = true;

			for(auto& s:strings)
			{
				if (s.startsWith("ID:",Qt::CaseInsensitive))
					passes_strings = passes_strings && mPosts[i].mMeta.mMsgId == RsGxsMessageId(s.right(s.length() - 3).toStdString());
				else
					passes_strings = passes_strings && QString::fromStdString(mPosts[i].mMeta.mMsgName).contains(s,Qt::CaseInsensitive);
			}

			if(passes_strings)
				mFilteredPosts.push_back(i);
		}
	}
}

int RsPostedPostsModel::rowCount(const QModelIndex& parent) const
{
    if(parent.column() > 0)
        return 0;

    if(!parent.isValid())
        return mDisplayedPosts.size();

    RsErr() << __PRETTY_FUNCTION__ << " rowCount cannot figure out the porper number of rows." << std::endl;
    return 0;
}

int RsPostedPostsModel::columnCount(const QModelIndex &/*parent*/) const
{
	return 1;
}

bool RsPostedPostsModel::getPostData(const QModelIndex& i,RsPostedPost& fmpe) const
{
	if(!i.isValid())
        return true;

    quintptr ref = i.internalId();
	uint32_t entry = 0;

	if(!convertRefPointerToTabEntry(ref,entry) || entry >= mDisplayedPosts.size())
		return false ;

    fmpe = displayedPost(entry);

	return true;

}

bool RsPostedPostsModel::hasChildren(const QModelIndex &parent) const
{
	if(!parent.isValid())
		return true;

	return false;	// by default, no post has children
}

bool RsPostedPostsModel::convertTabEntryToRefPointer(uint32_t entry,quintptr& ref)
{
	// the pointer is formed the following way:
	//
	//		[ 32 bits ]
	//
	// This means that the whole software has the following build-in limitation:
	//	  * 4 B   simultaenous posts. Should be enough !

	ref = (intptr_t)(entry+1);

	return true;
}

bool RsPostedPostsModel::convertRefPointerToTabEntry(quintptr ref, uint32_t& entry)
{
    intptr_t val = (intptr_t)ref;

    if(val > (1<<30))	// make sure the pointer is an int that fits in 32bits and not too big which would look suspicious
    {
        RsErr() << "(EE) trying to make a ChannelPostsModelIndex out of a number that is larger than 2^32-1 !" << std::endl;
        return false ;
    }
    if(val==0)
    {
        RsErr() << "(EE) trying to make a ChannelPostsModelIndex out of index 0." << std::endl;
        return false;
    }

	entry = val - 1;

	return true;
}

QModelIndex RsPostedPostsModel::index(int row, int column, const QModelIndex & parent) const
{
    if(row < 0 || column < 0)
		return QModelIndex();

    quintptr ref = getChildRef(parent.internalId(),row);

#ifdef DEBUG_CHANNEL_MODEL
	std::cerr << "index-3(" << row << "," << column << " parent=" << parent << ") : " << createIndex(row,column,ref) << std::endl;
#endif
	return createIndex(row,column,ref) ;
}

QModelIndex RsPostedPostsModel::parent(const QModelIndex& index) const
{
	if(!index.isValid())
		return QModelIndex();

	return QModelIndex();	// there's no hierarchy here. So nothing to do!
}

quintptr RsPostedPostsModel::getChildRef(quintptr ref,int index) const
{
	if (index < 0)
		return 0;

	if(ref == quintptr(0))
	{
		quintptr new_ref;
		convertTabEntryToRefPointer(index,new_ref);
		return new_ref;
	}
	else
		return 0 ;
}

quintptr RsPostedPostsModel::getParentRow(quintptr ref,int& row) const
{
	PostedPostsModelIndex ref_entry;

	if(!convertRefPointerToTabEntry(ref,ref_entry) || ref_entry >= mDisplayedPosts.size())
		return 0 ;

	if(ref_entry == 0)
	{
		RsErr() << "getParentRow() shouldn't be asked for the parent of NULL" << std::endl;
		row = 0;
	}
	else
		row = ref_entry-1;

	return 0;
}

int RsPostedPostsModel::getChildrenCount(quintptr ref) const
{
	//uint32_t entry = 0 ;

	if(ref == quintptr(0))
		return rowCount()-1;

	return 0;
}

QVariant RsPostedPostsModel::data(const QModelIndex& index, int role) const
{
#ifdef DEBUG_CHANNEL_MODEL
    std::cerr << "calling data(" << index << ") role=" << role << std::endl;
#endif

	if(!index.isValid())
		return QVariant();

	switch(role)
	{
	case Qt::SizeHintRole: return sizeHintRole(index.column()) ;
	case Qt::StatusTipRole:return QVariant();
	default: break;
	}

	quintptr ref = (index.isValid())?index.internalId():0 ;
	uint32_t entry = 0;

#ifdef DEBUG_CHANNEL_MODEL
	std::cerr << "data(" << index << ")" ;
#endif

	if(!ref)
	{
#ifdef DEBUG_CHANNEL_MODEL
		std::cerr << " [empty]" << std::endl;
#endif
		return QVariant() ;
	}

	if(!convertRefPointerToTabEntry(ref,entry) || entry >= mDisplayedPosts.size())
	{
#ifdef DEBUG_CHANNEL_MODEL
		std::cerr << "Bad pointer: " << (void*)ref << std::endl;
#endif
		return QVariant() ;
	}

	const RsPostedPost& fmpe(displayedPost(entry));

	switch(role)
	{
	case Qt::DisplayRole:    return displayRole   (fmpe,index.column()) ;
	case Qt::UserRole:	 	 return userRole      (fmpe,index.column()) ;
	default:
		return QVariant();
	}
}

QVariant RsPostedPostsModel::sizeHintRole(int /*col*/) const
{
	float factor = QFontMetricsF(QApplication::font()).height()/14.0f ;

	return QVariant( QSize(factor * 170, factor*14 ));
}

QVariant RsPostedPostsModel::displayRole(const RsPostedPost& fmpe,int col) const
{
	switch(col)
	{
    default:
    	return QString::fromUtf8(fmpe.mMeta.mMsgName.c_str());
		}


	return QVariant("[ERROR]");
}

QVariant RsPostedPostsModel::userRole(const RsPostedPost& fmpe,int col) const
{
	switch(col)
    {
    default:
        return QVariant::fromValue(fmpe);
    }
}

const RsGxsGroupId& RsPostedPostsModel::currentGroupId() const
{
	return mPostedGroup.mMeta.mGroupId;
}

bool RsPostedPostsModel::hasPostsBy(const RsGxsId& author_id) const
{
	for(const auto& post: mPosts)
		if(post.mMeta.mAuthorId == author_id)
			return true;

	return false;
}

void RsPostedPostsModel::updateBoard(const RsGxsGroupId& board_group_id)
{
    if(board_group_id.isNull())
        return;

    update_posts(board_group_id);
}

void RsPostedPostsModel::clear()
{
    initEmptyHierarchy();

	emit boardPostsLoaded();
}

class PostSorter
{
public:

    PostSorter(RsPostedPostsModel::SortingStrategy s) : mSortingStrategy(s) {}

	bool operator()(const RsPostedPost& p1,const RsPostedPost& p2) const
	{
        double s1, s2;

        switch(mSortingStrategy)
        {
        default:
        case RsPostedPostsModel::SORT_NEW_SCORE   :  s1 = p1.mNewScore; s2 = p2.mNewScore; break;
        case RsPostedPostsModel::SORT_TOP_SCORE   :  s1 = p1.mTopScore; s2 = p2.mTopScore; break;
        case RsPostedPostsModel::SORT_HOT_SCORE   :  s1 = p1.mHotScore; s2 = p2.mHotScore; break;
        }

        if(s1 != s2)
            return s1 > s2;

        // Equal scores (most posts under "Top"): newest first, then by id, so
        // that the order does not depend on the order the posts were read in,
        // and sorting again after a vote moves the voted post only.
        if(p1.mMeta.mPublishTs != p2.mMeta.mPublishTs)
            return p1.mMeta.mPublishTs > p2.mMeta.mPublishTs;

        return p1.mMeta.mMsgId < p2.mMeta.mMsgId;
	}

private:
    RsPostedPostsModel::SortingStrategy mSortingStrategy;
};

Qt::ItemFlags RsPostedPostsModel::flags(const QModelIndex& index) const
{
	if (!index.isValid())
		return Qt::ItemFlags();

	return QAbstractItemModel::flags(index) | Qt::ItemIsEditable;
}

void RsPostedPostsModel::setSortingStrategy(RsPostedPostsModel::SortingStrategy s)
{
    mSortingStrategy = s;
    std::sort(mPosts.begin(),mPosts.end(), PostSorter(s));
    rebuildPostIndex();

    // mFilteredPosts holds indices in mPosts, so it must follow the new order.
    computeFilteredPosts();

    if(mDisplayedStartIndex >= mFilteredPosts.size())
        mDisplayedStartIndex = 0;

    mDisplayedNbPosts = std::min(mDefaultDisplayedNbPosts, (uint32_t)mFilteredPosts.size() - mDisplayedStartIndex);

    updateDisplayedWindow();
}

void RsPostedPostsModel::setPostsInterval(int start,int nb_posts)
{
	if(start >= (int)mFilteredPosts.size())
		return;
	if(start < 0)
		start = 0;

    mDisplayedStartIndex = start;
    mDisplayedNbPosts = (uint32_t)std::min(nb_posts,(int)mFilteredPosts.size() - start);

    updateDisplayedWindow();
}

void RsPostedPostsModel::deepUpdate()
{
    // Rows are rebuilt from the data already in memory: no reload.

    beginResetModel();
    endResetModel();
}

void RsPostedPostsModel::setPosts(const RsPostedGroup& group, std::vector<RsPostedPost>& posts)
{
	const bool same_board = (group.mMeta.mGroupId == mPostedGroup.mMeta.mGroupId);

	if(!same_board)
	{
		// Do not keep showing the posts of the previous board while the
		// content of the new one is being fetched.

		beginResetModel();
		mDisplayedPosts.clear();
		mPostContents.clear();
		endResetModel();
	}

	mPostedGroup = group;

	createPostsArray(posts);

	std::sort(mPosts.begin(),mPosts.end(), PostSorter(mSortingStrategy));
	rebuildPostIndex();

	// Reload of the same board: the cached content entries still carry the
	// metadata of the previous load, give them the new one. Entries of posts
	// that are gone are pruned by the next commitDisplayedWindow().
	for(auto& it:mPostContents)
		if(const RsPostedPost *meta = findPost(it.first))
			setPostMetadata(it.second, *meta);

	// boardPostsLoaded() is emitted once the first window has its content.
	mLoadPending = true;

	if(same_board)
	{
		// Reload of the same board (a new post, a vote, a comment): the search filter and the page shown stay.
		computeFilteredPosts();

		if(mDisplayedStartIndex >= mFilteredPosts.size())
			mDisplayedStartIndex = 0;

		mDisplayedNbPosts = std::min(mDefaultDisplayedNbPosts, (uint32_t)mFilteredPosts.size() - mDisplayedStartIndex);

		updateDisplayedWindow();
	}
	else
	{
		uint32_t tmpval;
		setFilter(QStringList(),tmpval);
	}
}

void RsPostedPostsModel::update_posts(const RsGxsGroupId& group_id)
{
	if(group_id.isNull())
		return;

	// `this` is used on the GUI thread only, once `self` shows the model is alive.
	QPointer<RsPostedPostsModel> self(this);

	RsThread::async([this, self, group_id]()
	{
        // 1 - get message data from p3GxsChannels

        std::list<RsGxsGroupId> groupIds;
		std::vector<RsMsgMetaData> msg_metas;
		std::vector<RsPostedGroup> groups;

        groupIds.push_back(group_id);

		// The board's info can fail for a moment right after a post is published (its "last post" date is
		// being written): ask again, as for the summaries below. A failure must still end the load, or
		// the widget shows "Loading..." until the board is opened again.
		bool groupOk = false;
		for(int attempt=0; attempt<6 && !groupOk; ++attempt)
		{
			if(attempt)
				std::this_thread::sleep_for(std::chrono::milliseconds(250));
			groups.clear();
			groupOk = rsPosted->getBoardsInfo(groupIds,groups) && groups.size() == 1;
		}

		if(!groupOk)
		{
			std::cerr << __PRETTY_FUNCTION__ << " failed to retrieve channel group info for channel " << group_id << std::endl;
			RsQThreadUtils::postToObject( [self,this]() { if(self) emit boardPostsLoaded(); }, qApp );
			return;
        }

        RsPostedGroup group = groups[0];

        // Only read the post metadata: it is enough to sort (the scores come
        // from the service string) and to filter by title. The content of the
        // displayed posts is fetched afterwards (see updateDisplayedWindow()).
        // getBoardPostSummaries() waits 5 s at most, which a cold database can
        // exceed. The cancelled request still fills the meta cache, so retry.

		std::vector<RsMsgMetaData> metas;
		bool ok = false;

		for(int attempt=0; attempt<6 && !ok; ++attempt)
			ok = rsPosted->getBoardPostSummaries(group_id, metas);

		if(!ok)
		{
			RS_ERR("failed to retrieve the post summaries of board ", group_id);

			// Still end the load, so that the widget stops showing "Loading...".
			RsQThreadUtils::postToObject( [self,this]() { if(self) emit boardPostsLoaded(); }, qApp );
			return;
		}

		auto posts = std::make_shared<std::vector<RsPostedPost> >();
		posts->reserve(metas.size());

		rstime_t now = time(nullptr);

		for(auto& meta:metas)
		{
			RsPostedPost post;
			post.mMeta = std::move(meta);
			post.calculateScores(now);
			posts->push_back(std::move(post));
		}

        // 2 - update the model in the UI thread.

        RsQThreadUtils::postToObject( [group,posts,self,this]()
		{
            if(self)
                setPosts(group,*posts) ;
		}, qApp );

    });
}

void RsPostedPostsModel::createPostsArray(std::vector<RsPostedPost>& posts)
{
#ifdef TODO
    // Collect new versions of posts if any. For now Boards do not have versions, but if that ever happens, we'll be handlign it already. This code
    // is a blind copy of the channel code.

#ifdef DEBUG_CHANNEL_MODEL
    std::cerr << "Inserting channel posts" << std::endl;
#endif

    std::vector<uint32_t> new_versions ;
    for (uint32_t i=0;i<posts.size();++i)
    {
		if(posts[i].mMeta.mOrigMsgId == posts[i].mMeta.mMsgId)
			posts[i].mMeta.mOrigMsgId.clear();

#ifdef DEBUG_CHANNEL_MODEL
        std::cerr << "  " << i << ": name=\"" << posts[i].mMeta.mMsgName << "\" msg_id=" << posts[i].mMeta.mMsgId << ": orig msg id = " << posts[i].mMeta.mOrigMsgId << std::endl;
#endif

        if(!posts[i].mMeta.mOrigMsgId.isNull())
            new_versions.push_back(i) ;
    }

#ifdef DEBUG_CHANNEL_MODEL
    std::cerr << "New versions: " << new_versions.size() << std::endl;
#endif

    if(!new_versions.empty())
    {
#ifdef DEBUG_CHANNEL_MODEL
        std::cerr << "  New versions present. Replacing them..." << std::endl;
        std::cerr << "  Creating search map."  << std::endl;
#endif

        // make a quick search map
        std::map<RsGxsMessageId,uint32_t> search_map ;
		for (uint32_t i=0;i<posts.size();++i)
            search_map[posts[i].mMeta.mMsgId] = i ;

        for(uint32_t i=0;i<new_versions.size();++i)
        {
#ifdef DEBUG_CHANNEL_MODEL
            std::cerr << "  Taking care of new version  at index " << new_versions[i] << std::endl;
#endif

            uint32_t current_index = new_versions[i] ;
            uint32_t source_index  = new_versions[i] ;
#ifdef DEBUG_CHANNEL_MODEL
            RsGxsMessageId source_msg_id = posts[source_index].mMeta.mMsgId ;
#endif

            // What we do is everytime we find a replacement post, we climb up the replacement graph until we find the original post
            // (or the most recent version of it). When we reach this post, we replace it with the data of the source post.
            // In the mean time, all other posts have their MsgId cleared, so that the posts are removed from the list.

            //std::vector<uint32_t> versions ;
            std::map<RsGxsMessageId,uint32_t>::const_iterator vit ;

            while(search_map.end() != (vit=search_map.find(posts[current_index].mMeta.mOrigMsgId)))
            {
#ifdef DEBUG_CHANNEL_MODEL
                std::cerr << "    post at index " << current_index << " replaces a post at position " << vit->second ;
#endif

				// Now replace the post only if the new versionis more recent. It may happen indeed that the same post has been corrected multiple
				// times. In this case, we only need to replace the post with the newest version

				//uint32_t prev_index = current_index ;
				current_index = vit->second ;

				if(posts[current_index].mMeta.mMsgId.isNull())	// This handles the branching situation where this post has been already erased. No need to go down further.
                {
#ifdef DEBUG_CHANNEL_MODEL
                    std::cerr << "  already erased. Stopping." << std::endl;
#endif
                    break ;
                }

				if(posts[current_index].mMeta.mPublishTs < posts[source_index].mMeta.mPublishTs)
				{
#ifdef DEBUG_CHANNEL_MODEL
                    std::cerr << " and is more recent => following" << std::endl;
#endif
                    for(std::set<RsGxsMessageId>::const_iterator itt(posts[current_index].mOlderVersions.begin());itt!=posts[current_index].mOlderVersions.end();++itt)
						posts[source_index].mOlderVersions.insert(*itt);

					posts[source_index].mOlderVersions.insert(posts[current_index].mMeta.mMsgId);
					posts[current_index].mMeta.mMsgId.clear();	    // clear the msg Id so the post will be ignored
				}
#ifdef DEBUG_CHANNEL_MODEL
                else
                    std::cerr << " but is older -> Stopping" << std::endl;
#endif
            }
        }
    }
#endif

#ifdef DEBUG_CHANNEL_MODEL
    std::cerr << "Now adding " << posts.size() << " posts into array structure..." << std::endl;
#endif

    mPosts.clear();

    for (std::vector<RsPostedPost>::const_reverse_iterator it = posts.rbegin(); it != posts.rend(); ++it)
    {
        if(!(*it).mMeta.mMsgId.isNull())
		{
#ifdef DEBUG_CHANNEL_MODEL
            std::cerr << " adding post \"" << (*it).mMeta.mMsgName << "\"" << std::endl;
#endif
			mPosts.push_back(*it);
		}
#ifdef DEBUG_CHANNEL_MODEL
        else
            std::cerr << " skipped older version post \"" << (*it).mMeta.mMsgName << "\"" << std::endl;
#endif
    }
}

void RsPostedPostsModel::setAllMsgReadStatus(bool read)
{
    // Collect the posts whose status actually changes, persist them all in a
    // single background batch (one thread and one event for the whole set,
    // instead of one detached thread + one event per post, which froze the UI
    // on large boards), then update the local model and refresh once.

    std::vector<RsGxsMessageId> msgIds;
    msgIds.reserve(mPosts.size());

    for(uint32_t i=0;i<mPosts.size();++i)
    {
        bool post_status = !(IS_MSG_UNREAD(mPosts[i].mMeta.mMsgStatus) || IS_MSG_NEW(mPosts[i].mMeta.mMsgStatus));

        if(post_status != read)
            msgIds.push_back(mPosts[i].mMeta.mMsgId);
    }

    if(!msgIds.empty())
    {
        // Hand the id list over through a pointer: the lambda capture would
        // otherwise deep copy it.
        auto* ids = new std::vector<RsGxsMessageId>(std::move(msgIds));

        RsThread::async([boardId=mPostedGroup.mMeta.mGroupId, ids, read]()
        {
            rsPosted->setPostReadStatus(boardId, *ids, read);
            delete ids;
        } );
    }

    // The model is updated when the resulting READ_STATUS_CHANGED event comes
    // back (see handleEvent_main_thread()), through the same path as a batch
    // initiated by any other frontend (e.g. the webUI).
}
void RsPostedPostsModel::setMsgReadStatus(const QModelIndex& i,bool read_status)
{
	if(!i.isValid())
		return ;

	// no need to call preMods()/postMods() here because we'renot changing the model

	quintptr ref = i.internalId();
	uint32_t entry = 0;

	if(!convertRefPointerToTabEntry(ref,entry) || entry >= mDisplayedPosts.size())
		return ;

    const RsPostedPost *post = findPost(mDisplayedPosts[entry]);

    if(!post)
        return;

    RsGxsGroupId grpId = post->mMeta.mGroupId;
    RsGxsMessageId msgId = post->mMeta.mMsgId;

    bool current_read_status = !(IS_MSG_UNREAD(post->mMeta.mMsgStatus) || IS_MSG_NEW(post->mMeta.mMsgStatus));

    if(current_read_status != read_status)
        RsThread::async([msgId,grpId,read_status]()
        {
            // Call blocking API

            rsPosted->setPostReadStatus(RsGxsGrpMsgIdPair(grpId,msgId),read_status);
        } );
}

bool RsPostedPostsModel::hasMessage(const RsGxsMessageId& mid) const
{
	// getIndexOfMessage() only looks at the displayed page, so it cannot tell whether a post
	// beyond page 1 exists. navigate() filters on "ID:<msgId>", which matches mMeta.mMsgId only.

	for(const auto& post:mPosts)
		if(post.mMeta.mMsgId == mid)
			return true;

	return false;
}

QModelIndex RsPostedPostsModel::getIndexOfMessage(const RsGxsMessageId& mid) const
{
	// Linear search in the displayed rows only, which is a single page.

	for(uint32_t i=0;i<mDisplayedPosts.size();++i)
		if(mDisplayedPosts[i] == mid)
		{
			quintptr ref ;
			convertTabEntryToRefPointer(i,ref);

			return createIndex(i,0, ref);
		}

	return QModelIndex();
}
