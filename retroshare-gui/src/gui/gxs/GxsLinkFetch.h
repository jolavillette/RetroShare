/*******************************************************************************
 * retroshare-gui/src/gui/gxs/GxsLinkFetch.h                                   *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify       *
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

#pragma once

#include <QCoreApplication>
#include <QMessageBox>
#include <QPointer>
#include <QTimer>

#include <list>
#include <set>
#include <vector>

#include "gui/MainWindow.h"
#include "gui/gxs/GxsGroupFrameDialog.h"
#include "util/qtthreadsutils.h"
#include "util/rsthreads.h"

#include <retroshare/rsgxschannels.h>
#include <retroshare/rsgxsflags.h>
#include <retroshare/rsgxsforums.h>
#include <retroshare/rspeers.h>
#include <retroshare/rsposted.h>

/**
 * Opens the forum, channel or board of a RetroShare link, or one of its posts.
 *
 * When this node does not have the group, or does not have the post of a group
 * it is subscribed to, the friends online are asked for news (forums, and
 * channels with a library that has their call; boards have no such call and
 * wait for the next exchange with the friends). The node looks again every two
 * seconds and opens the target as soon as it is there. A box tells the user
 * what is going on; closing it stops the wait. Posts come only for the groups
 * this node is subscribed to: for another group, the group opens and the user
 * is told to subscribe.
 */
namespace GxsLinkFetch
{
enum class Kind { Forum, Channel, Board };

struct Target
{
	Kind kind;
	RsGxsGroupId groupId;
	RsGxsMessageId msgId; // null for a link to the group itself
	QString name;         // name of the group, or title of the post
};

/// What this node has of a target. Read off the GUI thread: the calls block.
struct State
{
	bool friendsOnline = false;
	bool haveGroup = false;
	bool subscribed = false;
	bool havePost = false;
};

/// Time between two looks, and number of looks.
constexpr int LOOK_EVERY_MS = 2000;
constexpr int LOOKS_AFTER_ASKING = 15;     // 30 s once the friends were asked
constexpr int LOOKS_WITHOUT_ASKING = 40;   // 80 s, more than a sync period of the friends

inline State lookUp(const Target& t)
{
	State s;

	std::list<RsPeerId> online;
	s.friendsOnline = rsPeers && rsPeers->getOnlineList(online) && !online.empty();

	const std::list<RsGxsGroupId> groupIds({t.groupId});
	const std::set<RsGxsMessageId> msgIds({t.msgId});

	switch (t.kind)
	{
	case Kind::Forum:
	{
		std::vector<RsGxsForumGroup> groups;
		if (!rsGxsForums || !rsGxsForums->getForumsInfo(groupIds, groups) || groups.empty())
			break;
		s.haveGroup = true;
		s.subscribed = IS_GROUP_SUBSCRIBED(groups[0].mMeta.mSubscribeFlags);
		std::vector<RsGxsForumMsg> msgs;
		s.havePost = t.msgId.isNull()
		        || (rsGxsForums->getForumContent(t.groupId, msgIds, msgs) && !msgs.empty());
		break;
	}
	case Kind::Channel:
	{
		std::vector<RsGxsChannelGroup> groups;
		if (!rsGxsChannels || !rsGxsChannels->getChannelsInfo(groupIds, groups) || groups.empty())
			break;
		s.haveGroup = true;
		s.subscribed = IS_GROUP_SUBSCRIBED(groups[0].mMeta.mSubscribeFlags);
		// A channel link may name a comment: it counts as the post.
		std::vector<RsGxsChannelPost> posts;
		std::vector<RsGxsComment> comments;
		std::vector<RsGxsVote> votes;
		s.havePost = t.msgId.isNull()
		        || (rsGxsChannels->getChannelContent(t.groupId, msgIds, posts, comments, votes)
		            && (!posts.empty() || !comments.empty()));
		break;
	}
	case Kind::Board:
	{
		std::vector<RsPostedGroup> groups;
		if (!rsPosted || !rsPosted->getBoardsInfo(groupIds, groups) || groups.empty())
			break;
		s.haveGroup = true;
		s.subscribed = IS_GROUP_SUBSCRIBED(groups[0].mMeta.mSubscribeFlags);
		std::vector<RsPostedPost> posts;
		std::vector<RsGxsComment> comments;
		std::vector<RsGxsVote> votes;
		s.havePost = t.msgId.isNull()
		        || (rsPosted->getBoardContent(t.groupId, msgIds, posts, comments, votes)
		            && (!posts.empty() || !comments.empty()));
		break;
	}
	}
	return s;
}

/// Asks the friends online for the news of this kind of group. False when the
/// library has no call for it: the news then come at the next exchange.
inline bool askFriends(Kind kind)
{
	switch (kind)
	{
	case Kind::Forum:
		RsThread::async([]() { if (rsGxsForums) rsGxsForums->requestSynchronization(); });
		return true;
	case Kind::Channel:
#ifdef RS_GXS_CHANNELS_REQUEST_SYNCHRONIZATION
		RsThread::async([]() { if (rsGxsChannels) rsGxsChannels->requestSynchronization(); });
		return true;
#else
		return false;
#endif
	case Kind::Board:
		return false;
	}
	return false;
}

inline MainWindow::Page pageOf(Kind kind)
{
	switch (kind)
	{
	case Kind::Forum: return MainWindow::Forums;
	case Kind::Channel: return MainWindow::Channels;
	case Kind::Board: return MainWindow::Posted;
	}
	return MainWindow::Forums;
}

inline QString titleOf(Kind kind)
{
	switch (kind)
	{
	case Kind::Forum: return QCoreApplication::translate("GxsLinkFetch", "Forum link");
	case Kind::Channel: return QCoreApplication::translate("GxsLinkFetch", "Channel link");
	case Kind::Board: return QCoreApplication::translate("GxsLinkFetch", "Board link");
	}
	return QString();
}

/// Shows the group, and the post when [withPost]. A group that has just come is
/// listed by its page a moment after its event: try again for ten seconds.
inline void show(const Target& t, bool withPost, int tries = 0)
{
	const MainWindow::Page page = pageOf(t.kind);
	if (tries == 0)
		MainWindow::showWindow(page);

	GxsGroupFrameDialog *dialog = dynamic_cast<GxsGroupFrameDialog*>(MainWindow::getPage(page));
	if (!dialog)
		return;

	if (dialog->navigate(t.groupId, withPost ? t.msgId : RsGxsMessageId()))
		return;

	if (tries < 10)
		QTimer::singleShot(1000, dialog, [t, withPost, tries]() { show(t, withPost, tries + 1); });
}

inline void inform(const Target& t, const QString& text)
{
	QMessageBox *box = new QMessageBox(QMessageBox::Information, titleOf(t.kind), text,
	                                   QMessageBox::Ok, MainWindow::getInstance());
	box->setTextFormat(Qt::PlainText);
	box->setAttribute(Qt::WA_DeleteOnClose);
	box->setModal(false);
	box->show();
}

inline void look(const Target& t, QPointer<QMessageBox> box, int n, int looks);

/// GUI thread: what to do once the node has said what it has.
inline void step(const Target& t, QPointer<QMessageBox> box, int n, int looks, const State& s)
{
	const bool waiting = n > 0;
	if (waiting && box.isNull())
		return; // the user closed the box: stop

	const bool post = !t.msgId.isNull();

	if (s.haveGroup && s.havePost)
	{
		if (box)
			box->close();
		show(t, true);
		return;
	}

	if (s.haveGroup && !s.subscribed)
	{
		// The posts of a group this node is not subscribed to do not come.
		if (box)
			box->close();
		show(t, false);
		inform(t, QCoreApplication::translate("GxsLinkFetch",
		        "The post \"%1\" is not on this computer. Your friends send the posts only of the "
		        "groups you are subscribed to: subscribe, then open the link again.").arg(t.name));
		return;
	}

	if (!waiting)
	{
		if (s.haveGroup)
			show(t, false); // the group, while its post is asked for

		if (!s.friendsOnline)
		{
			inform(t, (post ? QCoreApplication::translate("GxsLinkFetch",
			                      "The post \"%1\" is not on this computer, and no friend is online to send it.")
			                : QCoreApplication::translate("GxsLinkFetch",
			                      "\"%1\" is not on this computer, and no friend is online to send it."))
			              .arg(t.name));
			return;
		}

		const bool asked = askFriends(t.kind);
		looks = asked ? LOOKS_AFTER_ASKING : LOOKS_WITHOUT_ASKING;

		QString text;
		if (asked && post)
			text = QCoreApplication::translate("GxsLinkFetch",
			        "The post \"%1\" is not on this computer yet. The friends online were asked for it: "
			        "it opens as soon as one of them sends it.");
		else if (asked)
			text = QCoreApplication::translate("GxsLinkFetch",
			        "\"%1\" is not on this computer yet. The friends online were asked for it: "
			        "it opens as soon as one of them sends it.");
		else if (post)
			text = QCoreApplication::translate("GxsLinkFetch",
			        "The post \"%1\" is not on this computer yet. It opens as soon as a friend online "
			        "sends it, at the next exchange with them.");
		else
			text = QCoreApplication::translate("GxsLinkFetch",
			        "\"%1\" is not on this computer yet. It opens as soon as a friend online "
			        "sends it, at the next exchange with them.");

		box = new QMessageBox(QMessageBox::Information, titleOf(t.kind), text.arg(t.name),
		                      QMessageBox::Cancel, MainWindow::getInstance());
		box->setTextFormat(Qt::PlainText);
		box->setAttribute(Qt::WA_DeleteOnClose);
		box->setModal(false);
		box->show();
	}
	else if (n >= looks)
	{
		box->setText((post ? QCoreApplication::translate("GxsLinkFetch",
		                         "No friend online has sent the post \"%1\" yet. It will show in its "
		                         "place if one of them sends it later.")
		                   : QCoreApplication::translate("GxsLinkFetch",
		                         "No friend online has sent \"%1\" yet."))
		             .arg(t.name));
		box->setStandardButtons(QMessageBox::Ok);
		return;
	}

	QPointer<QMessageBox> b(box);
	QTimer::singleShot(LOOK_EVERY_MS, box.data(), [t, b, n, looks]() { look(t, b, n + 1, looks); });
}

/// Looks off the GUI thread, then goes on with step() on the GUI thread.
inline void look(const Target& t, QPointer<QMessageBox> box, int n, int looks)
{
	RsThread::async([t, box, n, looks]()
	{
		const State s = lookUp(t);
		RsQThreadUtils::postToObject([t, box, n, looks, s]() { step(t, box, n, looks, s); });
	});
}

/// Opens [t]: at once when this node has it, else once the friends sent it.
inline void open(const Target& t)
{
	look(t, QPointer<QMessageBox>(), 0, 0);
}

} // namespace GxsLinkFetch
