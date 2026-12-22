/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleWindow.cpp                              *
 *                                                                             *
 * Copyright (C) 2026 RetroShare Team <contact@retroshare.cc>                  *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify       *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,            *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of              *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the                *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/

#include "SimpleWindow.h"
#include "SimpleUi.h"

#include <QApplication>
#include <QClipboard>
#include <QCloseEvent>
#include <QDesktopServices>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QMessageBox>
#include <QPointer>
#include <QPushButton>
#include <QStackedWidget>
#include <QTimer>
#include <QTreeWidget>
#include <QUrl>
#include <QVBoxLayout>

#include "gui/MainWindow.h"
#include "rshare.h"
#include "gui/settings/rsharesettings.h"
#include "util/misc.h"
#include <QFile>
#include <QFileInfo>
#include <QDir>
#include <QDirIterator>
#include "util/RsFile.h"
#include <QScrollBar>
#include "retroshare/rstor.h"
#include "retroshare/rsinit.h"
#include <functional>
#include <QJsonObject>
#include <QJsonArray>
#include <QJsonDocument>
#include <QUrlQuery>
#include <QCryptographicHash>
#include <QNetworkProxy>
#include <QNetworkRequest>
#include <QNetworkReply>
#include <QNetworkAccessManager>
#include <QStandardPaths>
#include <QProcess>

#include <QButtonGroup>
#include <QComboBox>

#include "retroshare/rsfiles.h"
#include "retroshare/rsexpr.h"
#include "retroshare/rsgxschannels.h"
#include "retroshare/rsgxsflags.h"
#include "util/qtthreadsutils.h"
#include "util/rsthreads.h"

#include <QPainter>
#include <QDateTime>
#include <QDialog>
#include <QTextBrowser>
#include <algorithm>
#include "retroshare/rspeers.h"
#include "retroshare/rsfriendserver.h"
#include "retroshare/rsevents.h"
#include <QShowEvent>
#include <QRegularExpression>
#include <set>
#include "gui/RetroShareLink.h"

// The first picture embedded in a post's text (data: URL), for the posts that have no thumbnail.
static QByteArray firstPictureOf(const QString& html)
{
	static const QRegularExpression rx("src=[\"']data:image/[a-zA-Z+.-]+;base64,([A-Za-z0-9+/=\\s]+)[\"']");
	const QRegularExpressionMatch m = rx.match(html);
	if(!m.hasMatch())
		return QByteArray();
	QString b64 = m.captured(1);
	b64.remove(QRegularExpression("\\s"));
	return QByteArray::fromBase64(b64.toLatin1());
}

// Every download of the simple interface is in streaming mode: the file comes in order from its start,
// so that a film can be played while it downloads.
static bool requestStreaming(const std::string& name, const RsFileHash& hash, uint64_t size, const std::string& dest)
{
	if(!rsFiles || !rsFiles->FileRequest(name, hash, size, dest, RS_FILE_REQ_ANONYMOUS_ROUTING, std::list<RsPeerId>()))
		return false;
	rsFiles->setChunkStrategy(hash, FileChunksInfo::CHUNK_STRATEGY_STREAMING);
	return true;
}

// Posters of the posts of the followed channels, for the search results: by file (a post's attachments and
// links) and by film or series name. Filled by New releases, read by Search; GUI thread only.
static const QSize POSTER_SIZE(150, 210);
static QPixmap drawnPoster(const QString& title);
static QStringList plainWords(const QString& text);
static bool hasWords(const QString& text, const QStringList& words);
static bool startPlayer(const QString& path);
static QString searchNameOf(const QString& file_name, QString *kind);
static const int ROLE_COUNT = Qt::UserRole + 20;	// and the next ones: sources found by each query
static const QSize SEARCH_POSTER_SIZE(64, 64);	// square: a poster stands in it, a wide title logo stays readable
static QPixmap searchPosterFor(const QString& file_name, const RsFileHash& hash);
// Posters are looked up on the web for films and series only: a song or a source file may carry a film's name.
static bool isVideo(const QString& file_name)
{
	static const QStringList video = { "mkv", "mp4", "avi", "m4v", "mov", "mpg", "mpeg", "wmv", "webm", "ts", "m2ts", "vob",
	                                   "ogm", "ogv", "flv", "divx", "iso" };
	return video.contains(QFileInfo(file_name).suffix().toLower());
}
// The poster of a download is kept in the profile, by file: it stays when the post or the search is gone.
static const QSize DOWNLOAD_POSTER_SIZE(64, 64);
static const int DOWNLOAD_WEB_LOOKUPS_AT_ONCE = 1;
static const int WEB_LOOKUP_PAUSE_MS = 30000;	// before asking again for a refused name
static std::set<QString>& refusedNames();
static QString downloadPosterFile(const RsFileHash& hash);
static void keepDownloadPoster(const RsFileHash& hash, const QByteArray& picture, const QString& file);
static QByteArray knownPosterFor(const QString& file_name, const RsFileHash& hash);
// The key and kind of a file's film or series name, for the web lookup ("series" or "films").
static QString searchNameOf(const QString& file_name, QString *kind);
// Looks the name up on Wikipedia through Tor, once; calls back on the GUI thread with the poster.
static void webPoster(const QString& name, const QString& kind, QObject *context, std::function<void(const QPixmap&)> done);
static const int ROLE_POSTER_KEY = Qt::UserRole + 5;
static const int ROLE_POSTER_KIND = Qt::UserRole + 6;
static const int ROLE_HAS_POSTER = Qt::UserRole + 7;

// Every search row has a picture of the same size, empty when there is no poster: rows aligned, one height.
static QPixmap posterFrame(const QPixmap& poster = QPixmap(), const QSize& size = SEARCH_POSTER_SIZE)
{
	QPixmap frame(size);
	frame.fill(Qt::transparent);
	if(!poster.isNull())
	{
		const QPixmap p = poster.scaled(size, Qt::KeepAspectRatio, Qt::SmoothTransformation);
		QPainter painter(&frame);
		painter.drawPixmap((frame.width() - p.width()) / 2, (frame.height() - p.height()) / 2, p);
	}
	return frame;
}
static const int SEARCH_WEB_LOOKUPS_AT_ONCE = 2;	// web sites refuse bursts

// Posts asked from friends for a followed channel: one year, just under the 372 days posts are kept.
static const uint32_t SIMPLE_SYNC_PERIOD = 365 * 86400;

// Channel events (a new post, a channel followed, a channel brought by a friend) come from a core thread:
// start a short single-shot timer on the GUI thread, so a burst of events gives one reload.
static RsEventsHandlerId_t watchChannels(QObject *page, QTimer *soon)
{
	RsEventsHandlerId_t id = 0;
	QPointer<QObject> guard(page);
	if(rsEvents)
		rsEvents->registerEventsHandler([guard,soon](std::shared_ptr<const RsEvent>)
		{
			RsQThreadUtils::postToObject([guard,soon]() { if(guard && !soon->isActive()) soon->start(); }, guard.data());
		}, id, RsEventType::GXS_CHANNELS);
	return id;
}

// One dark look for the whole window, close to the mock-up.
static const char *SIMPLE_STYLE = R"(
QWidget { background: #0E1014; color: #ECEEF2; font-size: 11pt; }
QListWidget#menu { background: #13161C; border: none; border-right: 1px solid #222833; padding: 12px 8px; }
QListWidget#menu::item { padding: 10px 12px; border-radius: 8px; color: #A9B0BC; }
QListWidget#menu::item:selected { background: #222833; color: #ECEEF2; }
QLabel#title { font-size: 18pt; font-weight: bold; }
QLabel#hint { color: #A9B0BC; }
QLineEdit { background: #1A1E26; border: 1px solid #2A303B; border-radius: 8px; padding: 8px 10px; }
QLineEdit:focus { border-color: #FF9F43; }
QPushButton { background: #262C36; border: none; border-radius: 8px; padding: 8px 16px; }
QPushButton:hover { background: #2F3744; }
QPushButton#primary { background: #FF9F43; color: #17120A; font-weight: bold; }
QPushButton:checked { background: #FF9F43; color: #17120A; }
QPushButton:disabled { color: #5B6372; }
QPushButton#primary:disabled { background: #262C36; color: #5B6372; }
QTreeWidget, QListWidget { background: #171A21; color: #ECEEF2; border: 1px solid #262C36; border-radius: 8px; }
QTreeWidget::item, QListWidget::item { padding: 4px; color: #ECEEF2; }
QTreeWidget::item:selected, QListWidget::item:selected { background: #2A303B; color: #ECEEF2; }
QHeaderView::section { background: #13161C; color: #A9B0BC; border: none; padding: 6px; }
)";

static QLabel *makeTitle(const QString& text)
{
	QLabel *l = new QLabel(text);
	l->setObjectName("title");
	return l;
}

static QLabel *makeHint(const QString& text)
{
	QLabel *l = new QLabel(text);
	l->setObjectName("hint");
	l->setWordWrap(true);
	return l;
}

/******************************************************************************/
/*                                  Search                                    */
/******************************************************************************/

enum { SEARCH_COL_NAME = 0, SEARCH_COL_SIZE = 1, SEARCH_COL_SOURCES = 2 };
static const int ROLE_HASH = Qt::UserRole;
static const int ROLE_SIZE = Qt::UserRole + 1;

SimpleSearchPage::SimpleSearchPage(QWidget *parent): QWidget(parent), mKind("films"), mFilm(-1), mFilmsCount(0), mPending(0),
    mPosterDownloads(0), mFilmsRefused(false), mSearchCount(0), mEventHandlerId(0), mSends(0), mAnswered(0), mInFlight(0)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("Search")));
	l->addWidget(makeHint(tr("Choose what you look for and type a word of its name. "
	                         "The search goes through your friends, anonymously.")));

	QHBoxLayout *bar = new QHBoxLayout;
	mQuery = new QLineEdit;
	mQuery->setPlaceholderText(tr("What are you looking for?"));
	QPushButton *go = new QPushButton(tr("Search"));
	go->setObjectName("primary");
	bar->addWidget(mQuery, 1);
	bar->addWidget(go);
	l->addLayout(bar);

	QHBoxLayout *kinds = new QHBoxLayout;
	QButtonGroup *group = new QButtonGroup(this);
	for(const auto& k: std::vector<std::pair<QString,QString>>{ { "films", tr("Films") }, { "series", tr("Series") },
	                                                            { QString(), tr("All files") } })
	{
		QPushButton *b = new QPushButton(k.second);
		b->setCheckable(true);
		b->setChecked(k.first == mKind);
		group->addButton(b);
		kinds->addWidget(b);
		const QString kind = k.first;
		connect(b, &QPushButton::clicked, this, [this,kind]()
		{
			mKind = kind;
			if(!mQuery->text().trimmed().isEmpty())
				search();
		});
	}
	mBack = new QPushButton(tr("Back to the posters"));
	mFilmTitle = new QLabel;
	mFilmTitle->setStyleSheet("font-size: 14pt; font-weight: bold;");
	mFilmTitle->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);	// a long title does not widen the window
	kinds->addSpacing(24);
	kinds->addWidget(mBack);
	kinds->addWidget(mFilmTitle, 1);
	kinds->addStretch(0);
	l->addLayout(kinds);
	mBack->hide();

	mGrid = new QListWidget;
	mGrid->setViewMode(QListView::IconMode);
	mGrid->setIconSize(POSTER_SIZE);
	mGrid->setGridSize(QSize(POSTER_SIZE.width()+24, POSTER_SIZE.height()+84));	// two lines of title and the year
	mGrid->setResizeMode(QListView::Adjust);
	mGrid->setMovement(QListView::Static);
	mGrid->setWordWrap(true);
	mGrid->setUniformItemSizes(true);
	mGrid->setTextElideMode(Qt::ElideNone);
	connect(mGrid, SIGNAL(itemClicked(QListWidgetItem*)), this, SLOT(openFilm(QListWidgetItem*)));
	connect(mBack, SIGNAL(clicked()), this, SLOT(backToFilms()));

	mResults = new QTreeWidget;
	mResults->setHeaderLabels({ tr("Name"), tr("Size"), tr("Sources") });
	mResults->setRootIsDecorated(false);
	mResults->setSortingEnabled(true);
	mResults->sortByColumn(SEARCH_COL_SOURCES, Qt::DescendingOrder);
	mResults->header()->setStretchLastSection(false);
	mResults->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	mResults->header()->setSectionResizeMode(SEARCH_COL_NAME, QHeaderView::Stretch);
	mResults->setIconSize(SEARCH_POSTER_SIZE);
	mViews = new QStackedWidget;
	mViews->addWidget(mGrid);
	QWidget *files = new QWidget;
	QHBoxLayout *beside = new QHBoxLayout(files);
	beside->setContentsMargins(0, 0, 0, 0);
	mFilmPoster = new QLabel;
	mFilmPoster->setAlignment(Qt::AlignTop);
	mFilmPoster->hide();
	beside->addWidget(mFilmPoster);
	beside->addWidget(mResults, 1);
	mViews->addWidget(files);
	l->addWidget(mViews, 1);

	QHBoxLayout *bottom = new QHBoxLayout;
	mInfo = makeHint(QString());
	QPushButton *dl = new QPushButton(tr("Download"));
	dl->setObjectName("primary");
	dl->hide();	// nothing to download among the posters
	connect(mViews, &QStackedWidget::currentChanged, dl, [dl](int view) { dl->setVisible(view == 1); });
	mOthers = new QPushButton;
	mOthers->hide();
	connect(mOthers, SIGNAL(clicked()), this, SLOT(showOthers()));
	bottom->addWidget(mInfo, 1);
	bottom->addWidget(mOthers);
	bottom->addWidget(dl);
	l->addLayout(bottom);

	connect(go, SIGNAL(clicked()), this, SLOT(search()));
	connect(mQuery, SIGNAL(returnPressed()), this, SLOT(search()));
	connect(dl, SIGNAL(clicked()), this, SLOT(downloadSelected()));
	connect(mResults, SIGNAL(itemDoubleClicked(QTreeWidgetItem*,int)), this, SLOT(download(QTreeWidgetItem*)));

	// Results come from a core thread: over to the GUI thread.
	QPointer<SimpleSearchPage> self(this);
	if(rsEvents)
		rsEvents->registerEventsHandler([self](std::shared_ptr<const RsEvent> event)
		{
			auto e = std::dynamic_pointer_cast<const RsFileTransferEvent>(event);
			if(e && e->mFileTransferEventCode == RsFileTransferEventCode::NEW_DISTANT_SEARCH_RESULTS)
				RsQThreadUtils::postToObject([self,e]() { if(self) self->gotFiles(e->mRequestId, e->mResults); }, qApp);
		}, mEventHandlerId, RsEventType::FILE_TRANSFER);

	mRetryTimer = new QTimer(this);
	mRetryTimer->setSingleShot(true);
	connect(mRetryTimer, SIGNAL(timeout()), this, SLOT(sendSearch()));

	mLookupTimer = new QTimer(this);
	mLookupTimer->setSingleShot(true);
	mLookupTimer->setInterval(700);
	connect(mLookupTimer, SIGNAL(timeout()), this, SLOT(lookUpVisiblePosters()));
	connect(mResults->verticalScrollBar(), SIGNAL(valueChanged(int)), mLookupTimer, SLOT(start()));
}

// Posters from the web for the rows on screen that no followed channel gives, a few at a time.
void SimpleSearchPage::lookUpVisiblePosters()
{
	const QRect view = mResults->viewport()->rect();
	QTreeWidgetItem *it = mResults->itemAt(view.topLeft() + QPoint(1, 1));
	const uint32_t search_id = mSearchCount;

	while(it && mResults->visualItemRect(it).top() < view.bottom() && mInFlight < SEARCH_WEB_LOOKUPS_AT_ONCE)
	{
		const QString wanted = it->data(SEARCH_COL_NAME, ROLE_POSTER_KEY).toString();
		if(!wanted.isEmpty() && !it->data(SEARCH_COL_NAME, ROLE_HAS_POSTER).toBool() && mAsked.insert(wanted).second)
		{
			++mInFlight;
			QPointer<SimpleSearchPage> self(this);
			webPoster(wanted, it->data(SEARCH_COL_NAME, ROLE_POSTER_KIND).toString(), this, [self,wanted,search_id](const QPixmap& p)
			{
				if(!self)
					return;
				--self->mInFlight;
				if(self->mSearchCount != search_id)
					return;
				if(p.isNull() && refusedNames().erase(wanted))
					QTimer::singleShot(WEB_LOOKUP_PAUSE_MS, self, [self,wanted,search_id]()
					{
						if(!self || self->mSearchCount != search_id)
							return;
						self->mAsked.erase(wanted);
						self->mLookupTimer->start();
					});
				if(!p.isNull())
					for(int i = 0; i < self->mResults->topLevelItemCount(); ++i)
					{
						QTreeWidgetItem *row = self->mResults->topLevelItem(i);
						if(row->data(SEARCH_COL_NAME, ROLE_POSTER_KEY).toString() == wanted && !row->data(SEARCH_COL_NAME, ROLE_HAS_POSTER).toBool())
						{
							row->setIcon(SEARCH_COL_NAME, QIcon(posterFrame(p)));
							row->setData(SEARCH_COL_NAME, ROLE_HAS_POSTER, true);
						}
					}
				self->mLookupTimer->start();	// the next rows on screen
			});
		}
		it = mResults->itemBelow(it);
	}
}

void SimpleSearchPage::search()
{
	const QString query = mQuery->text().simplified();

	if(query.isEmpty() || !rsFiles)
		return;

	++mSearchCount;	// drops what is still on its way for an older search
	++mFilmsCount;
	mRequests.clear();
	mRetryTimer->stop();
	mQueries.clear();
	mGrid->clear();
	mResults->clear();
	mFilms.clear();
	mFilm = -1;
	mHidden.clear();
	mOthers->hide();
	mBack->hide();
	mFilmPoster->hide();
	mFilmTitle->clear();

	if(mKind.isEmpty())
	{
		searchFiles({ query });
		return;
	}

	// Films and series: the ones Wikipedia knows by that name, with their posters; the files of one on a click.
	mViews->setCurrentIndex(0);
	mInfo->setText(mKind == "films"? tr("Looking for the films with this name...") : tr("Looking for the series with this name..."));
	mFilmsRefused = false;
	mPosterDownloads = 0;
	mPending = 2;
	askFilms("en", query);
	askFilms("fr", query);

	const uint32_t films_id = mFilmsCount;
	QTimer::singleShot(45000, this, [this,films_id]()
	{
		if(mFilmsCount == films_id && mFilms.empty() && mPending > 0)
			filmsFailed(tr("Wikipedia does not answer: here are the files with these words."));
	});
}

void SimpleSearchPage::searchFiles(const QStringList& queries)
{
	++mSearchCount;
	mViews->setCurrentIndex(1);
	mResults->clear();
	mAsked.clear();
	mHidden.clear();
	mOthers->hide();
	mInfo->setText(tr("Searching... results arrive over a few minutes, as your friends answer."));

	mQueries = queries;
	mRequests.clear();
	mSends = 0;
	mAnswered = 0;
	sendSearch();
}

// A search goes once, to the friends connected at that moment: one sent while the links are being made, or
// lost with a link, would leave the page empty for ever. It is sent again, less and less often, until the first
// result. Only the results of one sending are shown: each sending finds the same files, counted as sources.
void SimpleSearchPage::sendSearch()
{
	static const std::vector<int> pauses = { 12, 20, 30, 45, 60, 90, 120 };	// seconds
	if(!rsFiles || mQueries.isEmpty() || mAnswered)
		return;

	const int sending = ++mSends;
	if(size_t(sending) <= pauses.size())
		mRetryTimer->start(1000 * pauses[sending - 1]);

	// All the words, in any order and whatever is between them: file names have dots, years, languages.
	for(int q = 0; q < mQueries.size(); ++q)
	{
		std::list<std::string> words;
		for(const QString& w: mQueries[q].split(' ', Qt::SkipEmptyParts))
			words.push_back(w.toUtf8().constData());
		uint32_t id;
		if(words.size() == 1)
			id = rsFiles->turtleSearch(words.front());
		else
		{
			RsRegularExpression::NameExpression all(RsRegularExpression::ContainsAllStrings, words, true);
			RsRegularExpression::LinearizedExpression e;
			all.linearize(e);
			id = rsFiles->turtleSearch(e);
		}
		mRequests[id] = { sending, q };
	}
}

void SimpleSearchPage::gotFiles(uint32_t request, const std::vector<TurtleFileInfoV2>& results)
{
	auto r = mRequests.find(request);
	if(r == mRequests.end() || results.empty())
		return;
	if(!mAnswered)
		mAnswered = r->second.sending;
	else if(mAnswered != r->second.sending)
		return;

	for(const TurtleFileInfoV2& f: results)
	{
		const QString name = QString::fromUtf8(f.fName.c_str());
		if(mFilm < 0 || isFileOfFilm(name))
			addResult(f.fHash, f.fName, f.fSize, r->second.query);
		else if(isVideo(name))
			mHidden.push_back({ f.fHash, f.fName, f.fSize, r->second.query });
	}
	showCount();
}

SimpleSearchPage::~SimpleSearchPage()
{
	if(rsEvents)
		rsEvents->unregisterEventsHandler(mEventHandlerId);
}

void SimpleSearchPage::addResult(const RsFileHash& hash, const std::string& name, uint64_t size, int query)
{
	const QString h = QString::fromStdString(hash.toStdString());

	// The same file from several sources: one row, more sources.
	for(int i = 0; i < mResults->topLevelItemCount(); ++i)
	{
		QTreeWidgetItem *it = mResults->topLevelItem(i);

		if(it->data(SEARCH_COL_NAME, ROLE_HASH).toString() == h)
		{
			// Both titles of a film find the same files: the sources of one query, not of the two.
			const int count = it->data(SEARCH_COL_NAME, ROLE_COUNT + query).toInt() + 1;
			it->setData(SEARCH_COL_NAME, ROLE_COUNT + query, count);
			if(count > it->data(SEARCH_COL_SOURCES, Qt::DisplayRole).toInt())
				it->setData(SEARCH_COL_SOURCES, Qt::DisplayRole, count);
			return;
		}
	}

	QTreeWidgetItem *it = new QTreeWidgetItem;
	it->setText(SEARCH_COL_NAME, QString::fromUtf8(name.c_str()));
	it->setData(SEARCH_COL_NAME, ROLE_HASH, h);
	it->setData(SEARCH_COL_NAME, ROLE_SIZE, QVariant::fromValue<qulonglong>(size));
	it->setText(SEARCH_COL_SIZE, misc::friendlyUnit(size));
	it->setData(SEARCH_COL_SOURCES, Qt::DisplayRole, 1);
	it->setData(SEARCH_COL_NAME, ROLE_COUNT + query, 1);
	it->setToolTip(SEARCH_COL_NAME, it->text(SEARCH_COL_NAME));
	if(mFilm >= 0)
	{
		mResults->addTopLevelItem(it);	// its poster is beside the list
		return;
	}
	const QPixmap poster = searchPosterFor(QString::fromUtf8(name.c_str()), RsFileHash(h.toStdString()));
	it->setIcon(SEARCH_COL_NAME, QIcon(posterFrame(poster)));
	it->setData(SEARCH_COL_NAME, ROLE_HAS_POSTER, !poster.isNull());
	mResults->addTopLevelItem(it);

	if(!poster.isNull())
		return;

	// No followed channel has it: Wikipedia, through Tor, for the rows on screen (lookUpVisiblePosters).
	QString kind;
	const QString wanted = searchNameOf(QString::fromUtf8(name.c_str()), &kind);
	if(wanted.length() < 3 || !isVideo(QString::fromUtf8(name.c_str())))
		return;
	it->setData(SEARCH_COL_NAME, ROLE_POSTER_KEY, wanted);
	it->setData(SEARCH_COL_NAME, ROLE_POSTER_KIND, kind);
	if(!mLookupTimer->isActive())
		mLookupTimer->start();
}

void SimpleSearchPage::downloadSelected()
{
	download(mResults->currentItem());
}

void SimpleSearchPage::download(QTreeWidgetItem *item)
{
	if(!item || !rsFiles)
		return;

	const std::string name = item->text(SEARCH_COL_NAME).toUtf8().constData();
	const RsFileHash hash(item->data(SEARCH_COL_NAME, ROLE_HASH).toString().toStdString());
	const uint64_t size = item->data(SEARCH_COL_NAME, ROLE_SIZE).toULongLong();

	if(requestStreaming(name, hash, size, ""))
	{
		const bool right_film = mFilm >= 0 && isFileOfFilm(item->text(SEARCH_COL_NAME));
		const QByteArray of_film = right_film? mFilms[mFilm].data : QByteArray();
		keepDownloadPoster(hash, of_film.isEmpty()? knownPosterFor(item->text(SEARCH_COL_NAME), hash) : of_film, item->text(SEARCH_COL_NAME));
		mInfo->setText(tr("\"%1\" is in your downloads.").arg(item->text(SEARCH_COL_NAME)));
	}
	else
		mInfo->setText(tr("You already have \"%1\", or it is already downloading.").arg(item->text(SEARCH_COL_NAME)));
}

/******************************************************************************/
/*                                 Downloads                                  */
/******************************************************************************/

enum { DL_COL_NAME = 0, DL_COL_PROGRESS = 1, DL_COL_STATE = 2 };

static QString stateInWords(const FileInfo& info)
{
	switch(info.downloadStatus)
	{
	case FT_STATE_DOWNLOADING:   return QObject::tr("Downloading, %1/s").arg(misc::friendlyUnit(uint64_t(info.tfRate * 1024.0)));
	case FT_STATE_WAITING:       return QObject::tr("Waiting for a source, RetroShare keeps trying");
	case FT_STATE_QUEUED:        return QObject::tr("Queued");
	case FT_STATE_PAUSED:        return QObject::tr("Paused");
	case FT_STATE_COMPLETE:      return QObject::tr("Done");
	case FT_STATE_CHECKING_HASH: return QObject::tr("Checking the file");
	case FT_STATE_FAILED:        return QObject::tr("Failed");
	default:                     return QString();
	}
}

SimpleDownloadsPage::SimpleDownloadsPage(QWidget *parent): QWidget(parent), mLookups(0)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("Downloads")));
	l->addWidget(makeHint(tr("You can close the window: downloads go on as long as RetroShare runs.")));

	mList = new QTreeWidget;
	mList->setHeaderLabels({ tr("Name"), tr("Progress"), tr("State") });
	mList->setRootIsDecorated(false);
	mList->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	mList->header()->setSectionResizeMode(DL_COL_NAME, QHeaderView::Stretch);
	mList->setIconSize(DOWNLOAD_POSTER_SIZE);
	l->addWidget(mList, 1);

	QHBoxLayout *buttons = new QHBoxLayout;
	mPause = new QPushButton(tr("Pause"));
	mCancel = new QPushButton(tr("Cancel"));
	mOpen = new QPushButton(tr("Open the folder"));
	mPlay = new QPushButton(tr("Play"));
	mPlay->setObjectName("primary");
	mPlay->setToolTip(tr("Watch or listen now, even while it downloads"));
	mPlay->setEnabled(false);
	buttons->addWidget(mPlay);
	buttons->addStretch(1);
	buttons->addWidget(mPause);
	buttons->addWidget(mCancel);
	buttons->addWidget(mOpen);
	l->addLayout(buttons);

	connect(mPause, SIGNAL(clicked()), this, SLOT(pauseOrResume()));
	connect(mCancel, SIGNAL(clicked()), this, SLOT(cancel()));
	connect(mOpen, SIGNAL(clicked()), this, SLOT(openFolder()));
	connect(mPlay, SIGNAL(clicked()), this, SLOT(play()));
	connect(mList, SIGNAL(itemDoubleClicked(QTreeWidgetItem*,int)), this, SLOT(play()));

	mTimer = new QTimer(this);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(refresh()));
	mTimer->start(2000);
	refresh();
}

RsFileHash SimpleDownloadsPage::currentHash() const
{
	QTreeWidgetItem *it = mList->currentItem();
	return it? RsFileHash(it->data(DL_COL_NAME, ROLE_HASH).toString().toStdString()) : RsFileHash();
}

void SimpleDownloadsPage::refresh()
{
	if(!rsFiles || !isVisible())
		return;

	std::list<RsFileHash> hashes;
	rsFiles->FileDownloads(hashes);

	// Keep the rows (and the selection): update, add the new ones, remove the gone ones.
	std::map<QString,QTreeWidgetItem*> rows;
	for(int i = 0; i < mList->topLevelItemCount(); ++i)
		rows[mList->topLevelItem(i)->data(DL_COL_NAME, ROLE_HASH).toString()] = mList->topLevelItem(i);

	for(const RsFileHash& hash: hashes)
	{
		FileInfo info;
		if(!rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
			continue;

		const QString h = QString::fromStdString(hash.toStdString());
		QTreeWidgetItem *it;
		auto found = rows.find(h);

		if(found == rows.end())
		{
			it = new QTreeWidgetItem;
			it->setData(DL_COL_NAME, ROLE_HASH, h);
			mList->addTopLevelItem(it);
		}
		else
		{
			it = found->second;
			rows.erase(found);
		}

		const int percent = info.size? int(100.0 * double(info.transfered) / double(info.size)) : 0;
		it->setText(DL_COL_NAME, QString::fromUtf8(info.fname.c_str()));
		if(it->icon(DL_COL_NAME).isNull())
			showPoster(it);
		it->setText(DL_COL_PROGRESS, tr("%1 % of %2").arg(percent).arg(misc::friendlyUnit(info.size)));
		it->setText(DL_COL_STATE, stateInWords(info));
		it->setData(DL_COL_STATE, Qt::UserRole, info.downloadStatus);
	}
	for(auto& r: rows)
		delete r.second;
	lookUpPosters();

	QTreeWidgetItem *cur = mList->currentItem();
	const uint32_t state = cur? cur->data(DL_COL_STATE, Qt::UserRole).toUInt() : FT_STATE_FAILED;
	mPause->setEnabled(cur && state != FT_STATE_COMPLETE);
	mPause->setText(state == FT_STATE_PAUSED? tr("Resume") : tr("Pause"));
	mCancel->setEnabled(cur && state != FT_STATE_COMPLETE);
	mPlay->setEnabled(cur != nullptr);
}

// The poster kept with the download, else one a followed channel or an earlier lookup gives; an empty frame
// otherwise, and the name to look up on the web.
void SimpleDownloadsPage::showPoster(QTreeWidgetItem *row)
{
	const RsFileHash hash(row->data(DL_COL_NAME, ROLE_HASH).toString().toStdString());
	const QString file = row->text(DL_COL_NAME);
	QPixmap p;

	if(!p.load(downloadPosterFile(hash)))
	{
		const QByteArray known = knownPosterFor(file, hash);
		if(p.loadFromData(known))
			keepDownloadPoster(hash, known, file);
	}
	row->setIcon(DL_COL_NAME, QIcon(posterFrame(p, DOWNLOAD_POSTER_SIZE)));
	row->setData(DL_COL_NAME, ROLE_HAS_POSTER, !p.isNull());

	if(p.isNull() && isVideo(file))
	{
		QString kind;
		row->setData(DL_COL_NAME, ROLE_POSTER_KEY, searchNameOf(file, &kind));
		row->setData(DL_COL_NAME, ROLE_POSTER_KIND, kind);
	}
}

// Each name once: the episodes of a series share one lookup.
void SimpleDownloadsPage::lookUpPosters()
{
	for(int i = 0; i < mList->topLevelItemCount() && mLookups < DOWNLOAD_WEB_LOOKUPS_AT_ONCE; ++i)
	{
		QTreeWidgetItem *it = mList->topLevelItem(i);
		const QString wanted = it->data(DL_COL_NAME, ROLE_POSTER_KEY).toString();
		if(wanted.length() < 3 || it->data(DL_COL_NAME, ROLE_HAS_POSTER).toBool() || !mAsked.insert(wanted).second)
			continue;

		++mLookups;
		QPointer<SimpleDownloadsPage> self(this);
		webPoster(wanted, it->data(DL_COL_NAME, ROLE_POSTER_KIND).toString(), this, [self,wanted](const QPixmap& p)
		{
			if(!self)
				return;
			--self->mLookups;
			if(p.isNull())
			{
				if(refusedNames().erase(wanted))	// the next refresh asks again
					QTimer::singleShot(WEB_LOOKUP_PAUSE_MS, self, [self,wanted]() { if(self) self->mAsked.erase(wanted); });
				return;
			}
			for(int i = 0; i < self->mList->topLevelItemCount(); ++i)
			{
				QTreeWidgetItem *row = self->mList->topLevelItem(i);
				if(row->data(DL_COL_NAME, ROLE_POSTER_KEY).toString() == wanted)
					self->showPoster(row);	// the lookup kept the picture: it is a known one now
			}
		});
	}
}

void SimpleDownloadsPage::pauseOrResume()
{
	QTreeWidgetItem *it = mList->currentItem();
	if(!it || !rsFiles)
		return;

	const bool paused = it->data(DL_COL_STATE, Qt::UserRole).toUInt() == FT_STATE_PAUSED;
	rsFiles->FileControl(currentHash(), paused? RS_FILE_CTRL_START : RS_FILE_CTRL_PAUSE);
	refresh();
}

void SimpleDownloadsPage::cancel()
{
	QTreeWidgetItem *it = mList->currentItem();
	if(!it || !rsFiles)
		return;

	if(QMessageBox::question(this, tr("Cancel the download"),
	                         tr("Cancel \"%1\"? What was received is deleted.").arg(it->text(DL_COL_NAME)))
	        != QMessageBox::Yes)
		return;

	rsFiles->FileCancel(currentHash());
	QFile::remove(downloadPosterFile(currentHash()));
	refresh();
}

SimpleDownloadsPage::~SimpleDownloadsPage()
{
	for(const QString& link: mPlayLinks)
		QFile::remove(link);
}

static bool startPlayer(const QString& path)
{
	// A media player rather than the program the desktop opens such files with (on some desktops an editor):
	// VLC or mpv when installed, else the desktop's choice.
	QString player = QStandardPaths::findExecutable("vlc");
#ifdef WINDOWS_SYS
	for(const QString& d: { qEnvironmentVariable("ProgramFiles"), qEnvironmentVariable("ProgramFiles(x86)") })
		if(player.isEmpty() && !d.isEmpty() && QFileInfo::exists(d + "/VideoLAN/VLC/vlc.exe"))
			player = d + "/VideoLAN/VLC/vlc.exe";
#endif
	if(player.isEmpty())
		player = QStandardPaths::findExecutable("mpv");

	return player.isEmpty()? QDesktopServices::openUrl(QUrl::fromLocalFile(path))
	                       : QProcess::startDetached(player, { path });
}

void SimpleDownloadsPage::play()
{
	const RsFileHash hash = currentHash();
	FileInfo info;
	if(hash.isNull() || !rsFiles || !rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
		return;

	const QString name = QString::fromUtf8(info.fname.c_str());
	QString path;

	if(info.downloadStatus == FT_STATE_COMPLETE)
		path = QString::fromUtf8(info.path.c_str());
	else
	{
		if(!misc::isPreviewable(QFileInfo(name).suffix()))
		{
			QMessageBox::information(this, tr("Play"), tr("This file can be opened once it is downloaded."));
			return;
		}
		// The rest of it comes in order from now on.
		rsFiles->setChunkStrategy(hash, FileChunksInfo::CHUNK_STRATEGY_STREAMING);

		if(info.transfered == 0)
		{
			QMessageBox::information(this, tr("Play"), tr("Nothing has arrived yet: Play works as soon as the start of "
			                                              "the file is here. It comes first."));
			return;
		}

		// The partial file has no name: a link with the file's name, so that the player knows its kind.
		// On Windows the link must be on the drive of the file: the partials folder; elsewhere the temp folder.
		const QString partial = QDir(QString::fromUtf8(rsFiles->getPartialsDirectory().c_str()))
		                        .absoluteFilePath(QString::fromStdString(hash.toStdString()));
#ifdef WINDOWS_SYS
		const QDir where(QString::fromUtf8(rsFiles->getPartialsDirectory().c_str()));
#else
		const QDir where = QDir::temp();
#endif
		path = where.absoluteFilePath(name);
		if(!QFileInfo::exists(path) && !RsFile::CreateLink(partial, path))
		{
			QMessageBox::warning(this, tr("Play"), tr("Cannot play this file now."));
			return;
		}
		if(!mPlayLinks.contains(path))
			mPlayLinks << path;
	}

	if(!startPlayer(path))
		QMessageBox::warning(this, tr("Play"), tr("No program found to play \"%1\".").arg(name));
}

void SimpleDownloadsPage::openFolder()
{
	if(!rsFiles)
		return;
	QDesktopServices::openUrl(QUrl::fromLocalFile(QString::fromUtf8(rsFiles->getDownloadDirectory().c_str())));
}

/******************************************************************************/
/*                                  Friends                                   */
/******************************************************************************/

SimpleFriendsPage::SimpleFriendsPage(QWidget *parent): QWidget(parent)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("Friends")));

	l->addWidget(makeHint(tr("Send this to a friend by mail, text or any messenger. "
	                         "When they paste it into their RetroShare, you are friends.")));
	QHBoxLayout *own = new QHBoxLayout;
	mOwnInvite = new QLineEdit;
	mOwnInvite->setReadOnly(true);
	QPushButton *copy = new QPushButton(tr("Copy"));
	copy->setObjectName("primary");
	own->addWidget(mOwnInvite, 1);
	own->addWidget(copy);
	l->addLayout(own);

	l->addWidget(makeHint(tr("A friend sent you an invite? Paste it here.")));
	QHBoxLayout *add = new QHBoxLayout;
	mFriendInvite = new QLineEdit;
	mFriendInvite->setPlaceholderText(tr("Paste the invite of your friend"));
	QPushButton *addButton = new QPushButton(tr("Add"));
	add->addWidget(mFriendInvite, 1);
	add->addWidget(addButton);
	l->addLayout(add);

	mFriendServerState = makeHint(QString());
	l->addWidget(mFriendServerState);

	mFriends = new QListWidget;
	l->addWidget(mFriends, 1);

	connect(copy, SIGNAL(clicked()), this, SLOT(copyInvite()));
	connect(addButton, SIGNAL(clicked()), this, SLOT(addFriend()));
	connect(mFriendInvite, SIGNAL(returnPressed()), this, SLOT(addFriend()));

	mTimer = new QTimer(this);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(refresh()));
	mTimer->start(5000);
	refresh();
}

void SimpleFriendsPage::refresh()
{
	if(!rsPeers || !isVisible())
		return;

	std::string invite;
	// The plain invite, as the classic home page gives it: without RADIX_FORMAT the library wraps it in a
	// https://me.retroshare.cc/ web address, which looks like a web site, not a RetroShare invite.
	if(mOwnInvite->text().isEmpty() && rsPeers->getShortInvite(invite, rsPeers->getOwnId(),
	                                                           RsPeers::defaultCertificateFlags | RetroshareInviteFlags::RADIX_FORMAT))
		mOwnInvite->setText(QString::fromStdString(invite));

	std::list<RsPeerId> ids;
	rsPeers->getFriendList(ids);

	mFriends->clear();
	int online = 0;

	for(const RsPeerId& id: ids)
	{
		RsPeerDetails det;
		if(!rsPeers->getPeerDetails(id, det))
			continue;

		const bool on = rsPeers->isOnline(id);
		online += on? 1 : 0;

		QString name = QString::fromUtf8(det.name.c_str());
		if(name.isEmpty())
			name = tr("Friend not met yet");

		mFriends->addItem((on? QString::fromUtf8("\u25CF  ") : QString::fromUtf8("\u25CB  ")) + name
		                  + (on? tr("  (connected)") : QString()));
	}

	QString fs;
	if(rsFriendServer)
		fs = rsFriendServer->isEnabled()? tr("RetroShare finds friends for you through Tor (friend server on). ")
		                                : tr("Automatic friends are off. ");
	mFriendServerState->setText(fs + tr("%1 friends, %2 connected.").arg(ids.size()).arg(online));
}

void SimpleFriendsPage::copyInvite()
{
	QApplication::clipboard()->setText(mOwnInvite->text());
}

void SimpleFriendsPage::addFriend()
{
	const std::string invite = mFriendInvite->text().trimmed().toUtf8().constData();

	if(invite.empty() || !rsPeers)
		return;

	bool ok = rsPeers->acceptInvite(invite);

	if(!ok)
	{
		// A short invite (the usual RetroShare ID).
		RsPeerDetails det;
		uint32_t err = 0;
		if(rsPeers->parseShortInvite(invite, det, err))
			ok = rsPeers->addSslOnlyFriend(det.id, det.gpg_id, det);
	}

	if(ok)
	{
		mFriendInvite->clear();
		QMessageBox::information(this, tr("Friend added"), tr("Done: you will be connected as soon as your friend is online."));
	}
	else
		QMessageBox::warning(this, tr("Friend not added"), tr("This is not a RetroShare invite. Copy it again, whole."));

	refresh();
}

/******************************************************************************/
/*                            Channel categories                              */
/******************************************************************************/

// The user files each channel under a category; New releases filters on it. Kept in the profile's settings.
static const QStringList CATEGORY_KEYS = { "films", "series", "music", "games", "software", "other" };

static QString categoryName(const QString& key)
{
	if(key == "films")    return QObject::tr("Films");
	if(key == "series")   return QObject::tr("Series");
	if(key == "music")    return QObject::tr("Music");
	if(key == "games")    return QObject::tr("Games");
	if(key == "software") return QObject::tr("Software");
	return QObject::tr("Other");
}

// A first guess from the channel's name, until the user chooses.
static QString guessCategory(const QString& name)
{
	const QString n = name.toLower();
	auto has = [&n](std::initializer_list<const char*> words) {
		for(const char *w: words) if(n.contains(QString::fromUtf8(w))) return true;
		return false; };

	if(has({"série", "serie", "series", "season", "saison"}))                       return "series";
	if(has({"film", "movie", "películ", "pelicul", "cinema", "cinéma", "4k", "release", "zombie"})) return "films";
	if(has({"music", "musique", "zik", "album", "mp3", "flac"}))                       return "music";
	if(has({"game", "jeu", "jeux"}))                                                   return "games";
	if(has({"software", "logiciel", "build", "program", "retroshare", "rhizolink"}))   return "software";
	return "other";
}

static QString channelCategory(const QString& channel_id, const QString& name)
{
	const QString chosen = Settings->valueFromGroup("SimpleUi", "ChannelCategory/" + channel_id, QString()).toString();
	return CATEGORY_KEYS.contains(chosen)? chosen : guessCategory(name);
}

/******************************************************************************/
/*                                New releases                                */
/******************************************************************************/

// Film and series channels post both: a post of either kind is a series when its title says so (a season,
// an episode, a complete series), else a film. Posts of the other channels keep their channel's category.
static QString postCategory(const QString& title, const QString& text, const QString& channel_category)
{
	if(channel_category != "films" && channel_category != "series")
		return channel_category;

	static const QRegularExpression series_title(QString::fromUtf8(
	        "\\bS\\d{1,2}(\\s*E\\d{1,3})?\\b|\\b\\d{1,2}x\\d{2}\\b|saison|season|[ée]pisode|int[ée]grale|"
	        "complete series|mini-?s[ée]rie|\\bs[ée]ries?\\b|en production|tv series"),
	        QRegularExpression::CaseInsensitiveOption | QRegularExpression::UseUnicodePropertiesOption);
	static const QRegularExpression series_text(QString::fromUtf8(
	        "\\bsaison\\s*\\d|\\bseason\\s*\\d|\\bS\\d{2}E\\d{2}\\b|\\d+\\s*[ée]pisodes"),
	        QRegularExpression::CaseInsensitiveOption | QRegularExpression::UseUnicodePropertiesOption);

	if(series_title.match(title).hasMatch())
		return "series";
	QString plain = text;
	plain.remove(QRegularExpression("<[^>]*>"));
	if(series_text.match(plain.left(4000)).hasMatch())
		return "series";
	return "films";
}

static const int NEWS_MAX_POSTS = 200;	// enough for the seasons of a series to meet

// A poster for a post without a thumbnail: a colour from its title, and the title.
static QPixmap drawnPoster(const QString& title)
{
	QPixmap p(POSTER_SIZE);
	const auto h = qHash(title);
	p.fill(QColor::fromHsv(int(h % 360), 120, 90));
	QPainter painter(&p);
	painter.setPen(QColor("#F2F2F2"));
	QFont f = painter.font();
	f.setBold(true);
	f.setPointSize(13);
	painter.setFont(f);
	painter.drawText(QRect(10, 10, POSTER_SIZE.width()-20, POSTER_SIZE.height()-20), Qt::AlignLeft | Qt::AlignBottom | Qt::TextWordWrap, title);
	return p;
}

static QPixmap posterOf(const SimpleNewsPage::Post& post)
{
	QPixmap thumb;

	if(!post.thumbnail.isEmpty() && thumb.loadFromData(post.thumbnail))
	{
		// Fit the poster box, on a dark background.
		QPixmap p(POSTER_SIZE);
		p.fill(QColor("#171A21"));
		QPixmap scaled = thumb.scaled(POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation);
		QPainter painter(&p);
		painter.drawPixmap((POSTER_SIZE.width()-scaled.width())/2, (POSTER_SIZE.height()-scaled.height())/2, scaled);
		return p;
	}
	return drawnPoster(post.title);
}

SimpleNewsPage::SimpleNewsPage(QWidget *parent): QWidget(parent), mEventHandlerId(0), mLoading(false), mAgain(false)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("New releases")));
	mInfo = makeHint(tr("The latest posts of all the channels you follow."));
	l->addWidget(mInfo);

	// One filter per category, by the category the user gave each channel (Channels page).
	QHBoxLayout *filters = new QHBoxLayout;
	QButtonGroup *group = new QButtonGroup(this);
	QStringList keys = CATEGORY_KEYS;
	keys.prepend(QString());
	for(const QString& k: keys)
	{
		QPushButton *b = new QPushButton(k.isEmpty()? tr("All") : categoryName(k));
		b->setCheckable(true);
		b->setChecked(k.isEmpty());
		b->setProperty("category", k);
		group->addButton(b);
		filters->addWidget(b);
		connect(b, SIGNAL(clicked()), this, SLOT(setFilter()));
	}
	filters->addStretch(1);
	mSearch = new QLineEdit;
	mSearch->setPlaceholderText(tr("Search in the posts"));
	mSearch->setClearButtonEnabled(true);
	mSearch->setFixedWidth(260);
	filters->addWidget(mSearch);
	l->addLayout(filters);
	mTyped = new QTimer(this);
	mTyped->setSingleShot(true);
	mTyped->setInterval(400);
	connect(mSearch, SIGNAL(textChanged(QString)), mTyped, SLOT(start()));
	connect(mSearch, SIGNAL(returnPressed()), mTyped, SLOT(start()));
	connect(mTyped, SIGNAL(timeout()), this, SLOT(refresh()));

	mGrid = new QListWidget;
	mGrid->setViewMode(QListView::IconMode);
	mGrid->setIconSize(POSTER_SIZE);
	mGrid->setGridSize(QSize(POSTER_SIZE.width()+20, POSTER_SIZE.height()+56));
	mGrid->setResizeMode(QListView::Adjust);
	mGrid->setMovement(QListView::Static);
	mGrid->setWordWrap(true);
	mGrid->setUniformItemSizes(true);
	l->addWidget(mGrid, 1);

	connect(mGrid, SIGNAL(itemDoubleClicked(QListWidgetItem*)), this, SLOT(open(QListWidgetItem*)));

	mTimer = new QTimer(this);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(refresh()));
	mTimer->start(120000);

	mSoon = new QTimer(this);
	mSoon->setSingleShot(true);
	mSoon->setInterval(2000);
	connect(mSoon, SIGNAL(timeout()), this, SLOT(refresh()));
	mEventHandlerId = watchChannels(this, mSoon);
}

SimpleNewsPage::~SimpleNewsPage()
{
	if(rsEvents)
		rsEvents->unregisterEventsHandler(mEventHandlerId);
}

void SimpleNewsPage::showEvent(QShowEvent *event)
{
	QWidget::showEvent(event);
	refresh();
}

void SimpleNewsPage::refresh()
{
	if(!rsGxsChannels || !isVisible())
		return;
	if(mLoading)
	{
		mAgain = true;
		return;
	}

	mLoading = true;
	QPointer<SimpleNewsPage> self(this);
	const QStringList words = plainWords(mSearch->text());

	// Blocking channel calls: not on the GUI thread.
	RsThread::async([self,words]()
	{
		std::vector<Post> posts;
		std::list<RsGroupMetaData> channels;
		rsGxsChannels->getChannelsSummaries(channels);

		struct Ref { qint64 ts; RsGxsGroupId channel; RsGxsMessageId msg; };
		std::vector<Ref> refs;
		std::map<RsGxsGroupId,std::string> names;

		for(const RsGroupMetaData& g: channels)
		{
			if(!IS_GROUP_SUBSCRIBED(g.mSubscribeFlags))
				continue;

			// Channels followed before, or from the classic interface, may still ask for one month only.
			if(rsGxsChannels->getSyncPeriod(g.mGroupId) < SIMPLE_SYNC_PERIOD)
				rsGxsChannels->setSyncPeriod(g.mGroupId, SIMPLE_SYNC_PERIOD);

			names[g.mGroupId] = g.mGroupName;
			std::vector<RsMsgMetaData> summaries;

			if(!rsGxsChannels->getContentSummaries(g.mGroupId, summaries))
				continue;

			for(const RsMsgMetaData& m: summaries)
				if(m.mParentId.isNull()	// posts, not comments
				   && (words.isEmpty() || hasWords(QString::fromUtf8(m.mMsgName.c_str()), words)))
					refs.push_back({ qint64(m.mPublishTs), g.mGroupId, m.mMsgId });
		}

		std::sort(refs.begin(), refs.end(), [](const Ref& a, const Ref& b) { return a.ts > b.ts; });
		if(refs.size() > size_t(NEWS_MAX_POSTS))
			refs.resize(NEWS_MAX_POSTS);

		std::map<RsGxsGroupId,std::set<RsGxsMessageId>> wanted;
		for(const Ref& r: refs)
			wanted[r.channel].insert(r.msg);

		for(const auto& w: wanted)
		{
			std::vector<RsGxsChannelPost> channel_posts;
			std::vector<RsGxsComment> comments;
			std::vector<RsGxsVote> votes;

			if(!rsGxsChannels->getChannelContent(w.first, w.second, channel_posts, comments, votes))
				continue;

			for(const RsGxsChannelPost& cp: channel_posts)
			{
				Post p;
				p.title = QString::fromUtf8(cp.mMeta.mMsgName.c_str());
				p.channel = QString::fromUtf8(names[w.first].c_str());
				p.channelId = QString::fromStdString(w.first.toStdString());
				p.text = QString::fromUtf8(cp.mMsg.c_str());
				p.publishTs = cp.mMeta.mPublishTs;
				if(!cp.mThumbnail.empty())
					p.thumbnail = QByteArray(reinterpret_cast<const char*>(cp.mThumbnail.mData), int(cp.mThumbnail.mSize));
				else
					p.thumbnail = firstPictureOf(p.text);	// many channels put the poster in the text
				p.files.assign(cp.mFiles.begin(), cp.mFiles.end());
				posts.push_back(std::move(p));
			}
		}

		std::sort(posts.begin(), posts.end(), [](const Post& a, const Post& b) { return a.publishTs > b.publishTs; });

		RsQThreadUtils::postToObject([self,posts]()
		{
			if(!self)
				return;
			self->mLoading = false;
			if(self->mAgain)
			{
				self->mAgain = false;
				self->mSoon->start();
			}
			self->showPosts(posts);
		}, qApp);
	});
}

void SimpleNewsPage::setFilter()
{
	if(QPushButton *b = qobject_cast<QPushButton*>(sender()))
		mFilter = b->property("category").toString();
	fillGrid();
}

static void indexPosters(const std::vector<SimpleNewsPage::Post>& posts);
static QString fileNamesOf(const SimpleNewsPage::Post& p);

void SimpleNewsPage::showPosts(const std::vector<Post>& posts)
{
	mPosts = posts;

	// Settings are read on the GUI thread only.
	for(Post& p: mPosts)
	{
		p.fileNames = fileNamesOf(p);
		p.category = postCategory(p.title, p.fileNames + "\n" + p.text, channelCategory(p.channelId, p.channel));	// file names first: the text is cut
	}

	indexPosters(mPosts);
	fillGrid();
}

// The name of a series in a post title: what comes before its year, season, quality or language.
static QString seriesName(const QString& title)
{
	static const QRegularExpression cut(QString::fromUtf8(
	        "\\s*(\\(|\\[|\\b(19|20)\\d{2}\\b|\\bS\\d{1,2}(\\s*E\\d{1,3})?\\b|\\bsaisons?\\b|\\bseasons?\\b|"
	        "\\bint[ée]grale\\b|\\bcomplete\\b|\\b(4k|2160p|1080p|720p|multi|french|truefrench|vostfr|vf|hdr|web)\\b)"),
	        QRegularExpression::CaseInsensitiveOption | QRegularExpression::UseUnicodePropertiesOption);
	QString name = title;
	const QRegularExpressionMatch m = cut.match(name);
	if(m.hasMatch() && m.capturedStart() > 0)
		name.truncate(m.capturedStart());
	while(!name.isEmpty() && QString(" -_.:,").contains(name.back()))
		name.chop(1);
	return name.trimmed().isEmpty()? title : name.trimmed();
}

static QString seriesKey(const QString& name)
{
	QString k;
	for(const QChar c: name.toLower())
		if(c.isLetterOrNumber())
			k += c;
	return k;
}

// The season of a post (S02, Saison 2, Season 2), in its title or else its text; 0 if none.
static int seasonOf(const QString& title, const QString& text)
{
	static const QRegularExpression rx(QString::fromUtf8("\\bS(\\d{1,2})(\\s*E\\d{1,3})?\\b|\\bsaison\\s*(\\d{1,2})|\\bseason\\s*(\\d{1,2})"),
	                                   QRegularExpression::CaseInsensitiveOption | QRegularExpression::UseUnicodePropertiesOption);
	QRegularExpressionMatch m = rx.match(title);
	if(!m.hasMatch())
	{
		QString plain = text;
		plain.remove(QRegularExpression("<[^>]*>"));
		m = rx.match(plain.left(2000));
	}
	if(!m.hasMatch())
		return 0;
	for(int g: { 1, 3, 4 })
		if(!m.captured(g).isEmpty())
			return m.captured(g).toInt();
	return 0;
}

// The seasons of the episodes a post gives (Show.S02E05.mkv, Show S02 E05...).
static std::set<int> seasonsOfFiles(const QString& names)
{
	static const QRegularExpression rx("\\bS(\\d{1,2})\\s*E\\d{1,3}", QRegularExpression::CaseInsensitiveOption);
	std::set<int> seasons;
	QRegularExpressionMatchIterator it = rx.globalMatch(names);
	while(it.hasNext())
		seasons.insert(it.next().captured(1).toInt());
	return seasons;
}

static QString seasonsText(std::set<int> seasons)
{
	// Season 0 holds the specials of a series.
	const bool specials = seasons.erase(0) > 0;
	QString text;
	if(seasons.size() == 1)
		text = QObject::tr("Season %1").arg(*seasons.begin());
	else if(!seasons.empty())
	{
		const int first = *seasons.begin(), last = *seasons.rbegin();
		if(int(seasons.size()) == last - first + 1)
			text = QObject::tr("Seasons %1 to %2").arg(first).arg(last);
		else
		{
			QStringList l;
			for(int s: seasons)
				l << QString::number(s);
			text = QObject::tr("Seasons %1").arg(l.join(", "));
		}
	}
	if(specials)
		text = text.isEmpty()? QObject::tr("Specials") : text + QObject::tr(" + specials");
	return text;
}

void SimpleNewsPage::fillGrid()
{
	mGrid->clear();
	mSeries.clear();
	mSeriesName.clear();

	if(mFilter == "series")
	{
		// One tile per series, its seasons under it; the posts are in date order, so the first one met is the
		// latest and gives the poster.
		std::vector<QString> order;
		for(size_t i = 0; i < mPosts.size(); ++i)
		{
			if(mPosts[i].category != "series")
				continue;
			const QString name = seriesName(mPosts[i].title);
			const QString key = seriesKey(name);
			if(!mSeries.count(key))
			{
				order.push_back(key);
				mSeriesName[key] = name;
			}
			mSeries[key].push_back(int(i));
		}
		for(const QString& key: order)
		{
			const std::vector<int>& posts = mSeries[key];
			std::set<int> seasons;
			for(int i: posts)
			{
				if(int s = seasonOf(mPosts[i].title, mPosts[i].text))
					seasons.insert(s);
				for(int s: seasonsOfFiles(mPosts[i].fileNames))
					seasons.insert(s);
			}
			QString under = seasonsText(seasons);
			if(posts.size() > 1)
				under = (under.isEmpty()? QString() : under + " - ") + tr("%1 posts").arg(posts.size());
			QListWidgetItem *it = new QListWidgetItem(QIcon(posterOf(mPosts[posts.front()])), mSeriesName[key] + "\n" + under);
			it->setData(Qt::UserRole, -1);
			it->setData(Qt::UserRole + 1, key);
			it->setToolTip(mSeriesName[key]);
			mGrid->addItem(it);
		}
	}
	else for(size_t i = 0; i < mPosts.size(); ++i)
	{
		if(!mFilter.isEmpty() && mPosts[i].category != mFilter)
			continue;

		QListWidgetItem *it = new QListWidgetItem(QIcon(posterOf(mPosts[i])), mPosts[i].title + "\n" + mPosts[i].channel);
		it->setData(Qt::UserRole, int(i));
		it->setToolTip(mPosts[i].title);
		mGrid->addItem(it);
	}

	if(!mSearch->text().trimmed().isEmpty())
		mInfo->setText(mGrid->count()? tr("%1 found in the channels you follow. Double-click one to see and download it.").arg(mGrid->count())
		                             : tr("No post with these words in the channels you follow. The Search page looks everywhere."));
	else
	mInfo->setText(mPosts.empty()?
	                   tr("Nothing yet: follow channels, or wait for your friends to bring the ones they follow.") :
	                   tr("The latest posts of all the channels you follow. Double-click one to see and download it."));
}

// One file to get for a post: attached to it, or behind a file or collection link in its text.
struct SimplePostFile
{
	std::string name;
	RsFileHash hash;
	uint64_t size;
	std::string folder;	// under the download folder, for the files of a collection
};

// A file or folder name from a post, made safe as one component of a path.
static std::string safeName(const std::string& name)
{
	std::string out;
	for(char c: name)
		out += (c == '/' || c == '\\' || c == ':')? '_' : c;
	if(out == "." || out == "..")
		out = "_";
	return out;
}

static void addTree(const RsFileTree& tree, RsFileTree::DirIndex dir, const std::string& folder,
                    std::vector<SimplePostFile>& out)
{
	const RsFileTree::DirData& dd = tree.directoryData(dir);
	for(uint64_t f: dd.subfiles)
	{
		const RsFileTree::FileData& fd = tree.fileData(f);
		out.push_back({ fd.name, fd.hash, fd.size, folder });
	}
	for(uint64_t d: dd.subdirs)
	{
		const std::string sub = safeName(tree.directoryData(d).name);
		addTree(tree, d, folder.empty()? sub : folder + "/" + sub, out);
	}
}

// Channels often give their files as retroshare:// links in the text, not as attachments: take both.
static std::vector<SimplePostFile> filesOfPost(const SimpleNewsPage::Post& p)
{
	std::vector<SimplePostFile> out;
	for(const RsGxsFile& f: p.files)
		out.push_back({ f.mName, f.mHash, f.mSize, std::string() });

	static const QRegularExpression rx("retroshare://[^\"'<>\\s]+");
	QRegularExpressionMatchIterator it = rx.globalMatch(p.text);
	while(it.hasNext())
	{
		QString url = it.next().captured(0);
		url.replace("&amp;", "&");
		RetroShareLink link(url);
		if(!link.valid())
			continue;

		if(link.type() == RetroShareLink::TYPE_FILE || link.type() == RetroShareLink::TYPE_EXTRAFILE)
			out.push_back({ link.name().toUtf8().constData(), RsFileHash(link.hash().toStdString()), link.size(),
			                std::string() });
		else if(link.type() == RetroShareLink::TYPE_FILE_TREE)
		{
			std::unique_ptr<RsFileTree> tree = RsFileTree::fromRadix64(link.radix().toStdString());
			if(tree && tree->numDirs() > 0)
				addTree(*tree, tree->root(), safeName(link.name().toUtf8().constData()), out);
		}
	}

	// Once each, whatever the number of links that name it.
	std::set<RsFileHash> seen;
	std::vector<SimplePostFile> unique;
	for(const SimplePostFile& f: out)
		if(!f.hash.isNull() && seen.insert(f.hash).second)
			unique.push_back(f);
	return unique;
}

static QString fileNamesOf(const SimpleNewsPage::Post& p)
{
	QStringList names;
	for(const SimplePostFile& f: filesOfPost(p))
		names << QString::fromUtf8(f.name.c_str());
	return names.join("\n");
}

struct SimplePosterIndex
{
	std::map<RsFileHash,QByteArray> byFile;
	std::map<QString,QByteArray> byName;	// key of a film or series name (seriesKey(seriesName(...)))
};
static SimplePosterIndex& posterIndex()
{
	static SimplePosterIndex index;
	return index;
}

static void indexPosters(const std::vector<SimpleNewsPage::Post>& posts)
{
	SimplePosterIndex& index = posterIndex();
	// Oldest first, so that the newest post of a name gives its poster.
	for(auto p = posts.rbegin(); p != posts.rend(); ++p)
	{
		if(p->thumbnail.isEmpty())
			continue;
		for(const SimplePostFile& f: filesOfPost(*p))
			index.byFile[f.hash] = p->thumbnail;
		const QString name = seriesName(p->title);
		index.byName[seriesKey(name)] = p->thumbnail;
		// "Game of thrones - House of the dragon": each part is a name a file may carry.
		for(const QString& part: name.split(" - ", Qt::SkipEmptyParts))
			if(part.trimmed().length() >= 4)
				index.byName[seriesKey(part)] = p->thumbnail;
	}
}

static QByteArray channelPosterFor(const QString& file_name, const RsFileHash& hash)
{
	const SimplePosterIndex& index = posterIndex();
	QByteArray data;
	auto f = index.byFile.find(hash);
	if(f != index.byFile.end())
		data = f->second;
	else
	{
		// "House.of.the.Dragon.S02E01.1080p.mkv" -> "House of the Dragon S02E01 1080p" -> "House of the Dragon"
		QString title = QFileInfo(file_name).completeBaseName();
		title.replace(QRegularExpression("[._]+"), " ");
		auto n = index.byName.find(seriesKey(seriesName(title)));
		if(n != index.byName.end())
			data = n->second;
	}
	return data;
}

static QPixmap searchPosterFor(const QString& file_name, const RsFileHash& hash)
{
	const QByteArray data = channelPosterFor(file_name, hash);
	QPixmap p;
	if(data.isEmpty() || !p.loadFromData(data))
		return QPixmap();
	return p.scaled(SEARCH_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation);
}

static QString searchNameOf(const QString& file_name, QString *kind)
{
	QString title = QFileInfo(file_name).completeBaseName();
	title.replace(QRegularExpression("[._]+"), " ");
	static const QRegularExpression episode("\\bS\\d{1,2}\\s*E\\d{1,3}\\b|\\bsaison\\b|\\bseason\\b", QRegularExpression::CaseInsensitiveOption);
	if(kind)
		*kind = episode.match(title).hasMatch()? "series" : "films";
	return seriesName(title);
}

// Posters found on the web, kept in the profile: a name is asked once, ever.
static QString webPosterFile(const QString& name)
{
	const QString dir = QString::fromUtf8(RsAccounts::AccountDirectory().c_str()) + "/simple-posters";
	QDir().mkpath(dir);
	return dir + "/" + seriesKey(name) + ".img";
}

// A file name and a page title that name the same film: the same but for a short ending ("Matrix" is not "Matrix
// Reloaded"), without what the title has in brackets ("Matrix (film)"), a leading article nor
// the number files add inside a title ("The Matrix 4 Resurrections" is "Matrix Resurrections").
static bool sameTitle(const QString& name, const QString& title)
{
	auto keys = [](const QString& t) {
		static const QRegularExpression article("^(the|a|an|le|la|les|un|une)\\s+|^l'", QRegularExpression::CaseInsensitiveOption);
		static const QRegularExpression inner("(?<=\\s)\\d\\s+(?=\\D)");
		QString bare = t;
		bare.remove(QRegularExpression("\\([^)]*\\)"));
		bare = bare.trimmed();
		bare.remove(article);
		QString plain = bare;
		plain.remove(inner);
		return QStringList{ seriesKey(bare), seriesKey(plain) };
	};
	for(const QString& a: keys(name))
		for(const QString& b: keys(title))
			if(a.length() >= 2 && b.length() >= 2 && (a.startsWith(b) || b.startsWith(a))
			   && 10 * qMin(a.length(), b.length()) >= 8 * qMax(a.length(), b.length()))
				return true;
	return false;
}

static QString downloadPosterFile(const RsFileHash& hash)
{
	const QString dir = QString::fromUtf8(RsAccounts::AccountDirectory().c_str()) + "/simple-posters";
	QDir().mkpath(dir);
	return dir + "/file-" + QString::fromStdString(hash.toStdString()) + ".img";
}

static void keepDownloadPoster(const RsFileHash& hash, const QByteArray& picture, const QString& file)
{
	if(picture.isEmpty())
		return;
	QFile f(downloadPosterFile(hash));
	if(f.open(QIODevice::WriteOnly))
		f.write(picture);

	// By its name too: the Media page knows the file, not its hash.
	const QString name = searchNameOf(file, nullptr);
	QFile n(webPosterFile(name));
	if(name.length() >= 3 && !n.exists() && n.open(QIODevice::WriteOnly))
		n.write(picture);
}

// A picture at hand, without asking the web: a followed channel's, else one an earlier lookup kept.
static QByteArray knownPosterFor(const QString& file_name, const RsFileHash& hash)
{
	const QByteArray data = channelPosterFor(file_name, hash);
	if(!data.isEmpty())
		return data;
	const QString name = searchNameOf(file_name, nullptr);
	if(name.length() < 3)
		return QByteArray();
	QFile f(webPosterFile(name));
	return f.open(QIODevice::ReadOnly)? f.readAll() : QByteArray();
}

// Tor keeps streams of different proxy users on different circuits (IsolateSOCKSAuth, on by default): another
// number is another exit address.
static int sWebCircuit = 0;

static QNetworkAccessManager *torWeb()
{
	// Through Tor only: without a Tor proxy, no web lookup, never in the clear.
	std::string host;
	uint16_t port = 0;
	RsTor::getProxyServerInfo(host, port);
	if(host.empty() || port == 0)
		return nullptr;

	static QPointer<QNetworkAccessManager> nam;
	if(!nam)
		nam = new QNetworkAccessManager(qApp);
	nam->setProxy(QNetworkProxy(QNetworkProxy::Socks5Proxy, QString::fromStdString(host), port,	// names resolved by Tor
	                            QString("posters%1").arg(sWebCircuit), "x"));
	return nam;
}

static QNetworkRequest webRequest(const QUrl& url)
{
	QNetworkRequest r(url);
	r.setHeader(QNetworkRequest::UserAgentHeader, "RetroShare-SimpleInterface/1.0 (poster lookup)");
	r.setTransferTimeout(60000);
	return r;
}

// Names whose lookup was refused or cut, not answered "no picture": they are asked again later.
static std::set<QString>& refusedNames()
{
	static std::set<QString> names;
	return names;
}

// Gets a page through Tor. An exit is shared by many people and web sites refuse the busy ones (429, 403): the
// same page is then asked from another exit. Calls done() with nothing when no exit gets it.
static void torGet(const QUrl& url, QObject *context, std::function<void(const QByteArray&)> done, int tries = 5)
{
	QNetworkAccessManager *nam = torWeb();
	if(!nam)
	{
		done(QByteArray());
		return;
	}
	const int circuit = sWebCircuit;
	QNetworkReply *reply = nam->get(webRequest(url));
	QObject::connect(reply, &QNetworkReply::finished, context, [reply,url,context,done,tries,circuit]()
	{
		reply->deleteLater();
		const int status = reply->attribute(QNetworkRequest::HttpStatusCodeAttribute).toInt();
		const QByteArray body = reply->readAll();
		const QString refused = body.startsWith('{')?	// Wikipedia says "too busy" in a normal page
		        QJsonDocument::fromJson(body).object()["error"].toObject()["code"].toString() : QString();
		if(reply->error() == QNetworkReply::NoError && status == 200 && refused.isEmpty() && !body.isEmpty())
			done(body);
		else if(tries <= 1 || status == 401 || status == 404)
			done(QByteArray());
		else
		{
			RsInfo() << "Poster lookup: " << url.host().toStdString() << " refused (HTTP " << status << " "
			         << refused.toStdString() << " " << reply->errorString().toStdString() << "), another Tor exit";
			if(circuit == sWebCircuit)	// the first refused request changes the exit for all
				++sWebCircuit;
			QTimer::singleShot(500, context, [url,context,done,tries]() { torGet(url, context, done, tries - 1); });
		}
	});
}

static void webPosterIn(const QStringList& langs, const QString& name, const QString& kind, QObject *context,
                        std::function<void(const QPixmap&)> done)
{
	if(langs.isEmpty())
	{
		done(QPixmap());
		return;
	}

	const QString lang = langs.front();
	const QString words = (kind == "series")? (lang == "fr"? " série télévisée" : " TV series") : " film";
	QUrl url(QString("https://%1.wikipedia.org/w/api.php").arg(lang));
	QUrlQuery q;
	q.addQueryItem("action", "query");
	q.addQueryItem("format", "json");
	q.addQueryItem("generator", "search");
	q.addQueryItem("gsrsearch", name + words);
	q.addQueryItem("gsrlimit", "5");
	q.addQueryItem("prop", "pageimages|description");
	q.addQueryItem("piprop", "thumbnail");
	q.addQueryItem("pilicense", "any");	// film posters are not free pictures: without it, none of them
	q.addQueryItem("pithumbsize", "300");
	url.setQuery(q);

	torGet(url, context, [langs,name,kind,context,done](const QByteArray& page_list)
	{
		if(page_list.isEmpty())
			refusedNames().insert(name);
		// Only a page about a film or a series whose title is the name: the first search hit is often
		// something else (a place, a book) with an unrelated picture.
		static const QRegularExpression about(QString::fromUtf8("film|s[ée]rie|series|t[ée]l[ée]film|feuilleton|television|anim"),
		                                      QRegularExpression::CaseInsensitiveOption | QRegularExpression::UseUnicodePropertiesOption);
		QString image;
		int best = 1000;
		const QJsonObject pages = QJsonDocument::fromJson(page_list).object()["query"].toObject()["pages"].toObject();
		for(const QJsonValue& v: pages)
		{
			const QJsonObject page = v.toObject();
			const QString source = page["thumbnail"].toObject()["source"].toString();
			const int index = page["index"].toInt(999);
			if(source.isEmpty() || index >= best || !about.match(page["description"].toString()).hasMatch())
				continue;
			if(!sameTitle(name, page["title"].toString()))
				continue;
			image = source;
			best = index;
		}

		if(image.isEmpty())
		{
			if(langs.size() > 1)
				webPosterIn(langs.mid(1), name, kind, context, done);	// the next language
			else
			{
				RsInfo() << "Poster lookup: none for \"" << name.toStdString() << "\""
				         << (refusedNames().count(name)? ", refused: asked again later" : "");
				done(QPixmap());
			}
			return;
		}
		torGet(QUrl(image), context, [name,done](const QByteArray& data)
		{
			QPixmap p;
			if(data.isEmpty() || !p.loadFromData(data))
			{
				refusedNames().insert(name);
				done(QPixmap());
				return;
			}
			QFile f(webPosterFile(name));
			if(f.open(QIODevice::WriteOnly))
				f.write(data);
			refusedNames().erase(name);
			RsInfo() << "Poster lookup: found for \"" << name.toStdString() << "\"";
			done(p.scaled(SEARCH_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation));
		});
	});
}

// The key of The Movie Database (api.themoviedb.org, v3): given at build time (RS_SIMPLE_TMDB_KEY, kept out of
// the sources) or in the settings (SimpleUi/TmdbKey). None: Wikipedia only.
static QString tmdbKey()
{
	const QString set = Settings->valueFromGroup("SimpleUi", "TmdbKey", QString()).toString().trimmed();
	if(!set.isEmpty())
		return set;
#ifdef RS_SIMPLE_TMDB_KEY
	return QString(RS_SIMPLE_TMDB_KEY);
#else
	return QString();
#endif
}

// A poster from The Movie Database: a TV search for a series, a film search otherwise; the first result whose
// title is the name. Calls done() with a null picture when there is none.
static void tmdbPoster(const QString& name, const QString& kind, QObject *context, std::function<void(const QPixmap&)> done)
{
	const QString key = tmdbKey();
	if(key.isEmpty())
	{
		done(QPixmap());
		return;
	}
	const bool tv = (kind == "series");
	QUrl url(QString("https://api.themoviedb.org/3/search/%1").arg(tv? "tv" : "movie"));
	QUrlQuery q;
	q.addQueryItem("api_key", key);
	q.addQueryItem("query", name);
	q.addQueryItem("language", "fr-FR");
	q.addQueryItem("include_adult", "true");
	url.setQuery(q);

	torGet(url, context, [name,tv,context,done](const QByteArray& found)
	{
		QString poster;
		const QJsonArray results = QJsonDocument::fromJson(found).object()["results"].toArray();
		for(const QJsonValue& v: results)
		{
			const QJsonObject r = v.toObject();
			const QString path = r["poster_path"].toString();
			if(path.isEmpty())
				continue;
			const QStringList titles = tv? QStringList{ r["name"].toString(), r["original_name"].toString() }
			                             : QStringList{ r["title"].toString(), r["original_title"].toString() };
			bool same = false;
			for(const QString& t: titles)
				same = same || sameTitle(name, t);
			if(same || results.size() == 1)
			{
				poster = path;
				break;
			}
		}
		if(poster.isEmpty())
		{
			done(QPixmap());
			return;
		}
		torGet(QUrl("https://image.tmdb.org/t/p/w185" + poster), context, [name,done](const QByteArray& data)
		{
			QPixmap p;
			if(data.isEmpty() || !p.loadFromData(data))
			{
				done(QPixmap());
				return;
			}
			QFile f(webPosterFile(name));
			if(f.open(QIODevice::WriteOnly))
				f.write(data);
			done(p);
		});
	});
}

static void webPoster(const QString& name, const QString& kind, QObject *context, std::function<void(const QPixmap&)> done)
{
	QPixmap kept;
	if(kept.load(webPosterFile(name)))
	{
		done(kept.scaled(SEARCH_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation));
		return;
	}
	// The Movie Database has the posters; Wikipedia, mostly title logos, when it has nothing or no key is given.
	QPointer<QObject> guard(context);
	tmdbPoster(name, kind, context, [guard,name,kind,done](const QPixmap& p)
	{
		if(!p.isNull())
			done(p.scaled(SEARCH_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation));
		else if(guard)
			webPosterIn({ "en", "fr" }, name, kind, guard.data(), done);	// the English one has the posters
	});
}

/******************************************************************************/
/*                                   Media                                    */
/******************************************************************************/

static const int ROLE_MEDIA = Qt::UserRole;	// index of the file, -1 for a series
static const int ROLE_MEDIA_KEY = Qt::UserRole + 1;
static const int ROLE_MEDIA_NAME = Qt::UserRole + 2;	// still to look up on the web, else empty

SimpleMediaPage::SimpleMediaPage(QWidget *parent): QWidget(parent), mLookups(0), mLoading(false)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("Media")));
	mInfo = makeHint(QString());
	l->addWidget(mInfo);

	QHBoxLayout *bar = new QHBoxLayout;
	mSearch = new QLineEdit;
	mSearch->setPlaceholderText(tr("Search in what you downloaded"));
	mSearch->setClearButtonEnabled(true);
	mBack = new QPushButton(tr("Back"));
	mBack->hide();
	bar->addWidget(mBack);
	bar->addWidget(mSearch, 1);
	l->addLayout(bar);

	mGrid = new QListWidget;
	mGrid->setViewMode(QListView::IconMode);
	mGrid->setIconSize(POSTER_SIZE);
	mGrid->setGridSize(QSize(POSTER_SIZE.width()+24, POSTER_SIZE.height()+84));
	mGrid->setResizeMode(QListView::Adjust);
	mGrid->setMovement(QListView::Static);
	mGrid->setWordWrap(true);
	mGrid->setTextElideMode(Qt::ElideNone);
	l->addWidget(mGrid, 1);

	QHBoxLayout *buttons = new QHBoxLayout;
	mPlay = new QPushButton(tr("Play"));
	mPlay->setObjectName("primary");
	mPlay->setEnabled(false);
	mFolder = new QPushButton(tr("Open the folder"));
	buttons->addWidget(mPlay);
	buttons->addStretch(1);
	buttons->addWidget(mFolder);
	l->addLayout(buttons);

	connect(mSearch, SIGNAL(textChanged(QString)), this, SLOT(fill()));
	connect(mBack, SIGNAL(clicked()), this, SLOT(back()));
	connect(mPlay, SIGNAL(clicked()), this, SLOT(open()));
	connect(mFolder, SIGNAL(clicked()), this, SLOT(openFolder()));
	connect(mGrid, SIGNAL(itemDoubleClicked(QListWidgetItem*)), this, SLOT(open()));
	connect(mGrid, SIGNAL(itemSelectionChanged()), this, SLOT(selectionChanged()));
}

// What is in the download folder now: files moved or deleted since are no longer there.
void SimpleMediaPage::refresh()
{
	if(!rsFiles || mLoading)
		return;
	mLoading = true;
	const QString dir = QString::fromUtf8(rsFiles->getDownloadDirectory().c_str());
	QPointer<SimpleMediaPage> self(this);

	// A slow or sleeping disk must not freeze the window.
	RsThread::async([self,dir]()
	{
		static const QStringList music = { "mp3", "flac", "ogg", "opus", "m4a", "wav", "wma", "aac", "ape", "aiff" };
		std::vector<Media> found;
		QDirIterator it(dir, QDir::Files, QDirIterator::Subdirectories);
		while(it.hasNext() && found.size() < 20000)
		{
			it.next();
			const QFileInfo f = it.fileInfo();
			const bool song = music.contains(f.suffix().toLower());
			if(!song && !isVideo(f.fileName()))
				continue;
			QString kind;
			Media m;
			m.path = f.absoluteFilePath();
			m.name = searchNameOf(f.fileName(), &kind);
			m.series = !song && kind == "series";
			m.music = song;
			m.key = seriesKey(m.name);
			m.when = f.lastModified().toSecsSinceEpoch();
			m.size = f.size();
			found.push_back(m);
		}
		std::sort(found.begin(), found.end(), [](const Media& a, const Media& b) { return a.when > b.when; });
		RsQThreadUtils::postToObject([self,found]()
		{
			if(!self)
				return;
			self->mLoading = false;
			self->mMedia = found;
			self->fill();
		}, qApp);
	});
}

void SimpleMediaPage::fill()
{
	const QStringList words = plainWords(mSearch->text());
	const QString selected = mGrid->currentItem()? mGrid->currentItem()->toolTip() : QString();
	mGrid->clear();

	auto add = [this,&selected](const Media& m, int index, const QString& label, const QString& tip)
	{
		QPixmap p;
		const bool known = !m.music && p.loadFromData(knownPosterFor(QFileInfo(m.path).fileName(), RsFileHash()));
		QPixmap card(POSTER_SIZE);
		card.fill(QColor("#0B0D11"));
		if(known)
		{
			const QPixmap in = p.scaled(POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation);
			QPainter painter(&card);
			painter.drawPixmap((card.width() - in.width()) / 2, (card.height() - in.height()) / 2, in);
		}
		else
			card = drawnPoster(m.name);
		QListWidgetItem *it = new QListWidgetItem(QIcon(card), label);
		it->setSizeHint(mGrid->gridSize());
		it->setToolTip(tip);
		it->setData(ROLE_MEDIA, index);
		it->setData(ROLE_MEDIA_KEY, m.key);
		it->setData(ROLE_MEDIA_NAME, known || m.music || (index >= 0 && m.series)? QString() : m.name);
		mGrid->addItem(it);
		if(tip == selected)
			mGrid->setCurrentItem(it);
	};

	if(!mSeries.isEmpty())
	{
		// The episodes of one series, in their order.
		std::vector<int> episodes;
		for(size_t i = 0; i < mMedia.size(); ++i)
			if(mMedia[i].series && mMedia[i].key == mSeries)
				episodes.push_back(int(i));
		std::sort(episodes.begin(), episodes.end(), [this](int a, int b)
		{ return QFileInfo(mMedia[a].path).fileName().compare(QFileInfo(mMedia[b].path).fileName(), Qt::CaseInsensitive) < 0; });
		static const QRegularExpression number("S(\\d{1,2})[ ._-]*E(\\d{1,3})", QRegularExpression::CaseInsensitiveOption);
		for(int i: episodes)
		{
			const QString file = QFileInfo(mMedia[i].path).fileName();
			const QRegularExpressionMatch m = number.match(file);
			add(mMedia[i], i, m.hasMatch()? tr("Season %1, episode %2").arg(m.captured(1).toInt()).arg(m.captured(2).toInt()) : file, file);
		}
		mInfo->setText(episodes.empty()? QString() : tr("%1: %2 episodes. Double-click one to play it.").arg(mMedia[episodes.front()].name).arg(episodes.size()));
		selectionChanged();
		return;
	}

	std::map<QString,int> episodes;	// a series is one tile
	for(const Media& m: mMedia)
		if(m.series)
			++episodes[m.key];
	std::set<QString> shown;
	for(size_t i = 0; i < mMedia.size(); ++i)
	{
		const Media& m = mMedia[i];
		const QString file = QFileInfo(m.path).fileName();
		if(!words.isEmpty() && !hasWords(m.path.mid(QFileInfo(m.path).path().lastIndexOf('/') + 1), words))
			continue;
		if(!m.series)
			add(m, int(i), m.name, file);
		else if(shown.insert(m.key).second)
			add(m, -1, m.name + " (" + (episodes[m.key] == 1? tr("1 episode") : tr("%1 episodes").arg(episodes[m.key])) + ")", m.name);
	}
	mInfo->setText(mMedia.empty()? tr("Nothing yet: what you download shows here, ready to play.") :
	               mGrid->count()? tr("What you downloaded, the latest first. Double-click to play.") : tr("Nothing with these words."));
	selectionChanged();
	lookUpPosters();
}

void SimpleMediaPage::selectionChanged()
{
	QListWidgetItem *it = mGrid->currentItem();
	mPlay->setEnabled(it != nullptr);
	mPlay->setText(it && it->data(ROLE_MEDIA).toInt() < 0? tr("Episodes") : tr("Play"));
}

void SimpleMediaPage::open()
{
	QListWidgetItem *it = mGrid->currentItem();
	if(!it)
		return;
	const int i = it->data(ROLE_MEDIA).toInt();
	if(i < 0)
	{
		mSeries = it->data(ROLE_MEDIA_KEY).toString();
		mBack->show();
		mSearch->setEnabled(false);
		fill();
		return;
	}
	if(size_t(i) < mMedia.size() && !startPlayer(mMedia[i].path))
		QMessageBox::warning(this, tr("Play"), tr("No program found to play \"%1\".").arg(it->toolTip()));
}

void SimpleMediaPage::back()
{
	mSeries.clear();
	mBack->hide();
	mSearch->setEnabled(true);
	fill();
}

void SimpleMediaPage::openFolder()
{
	QListWidgetItem *it = mGrid->currentItem();
	const int i = it? it->data(ROLE_MEDIA).toInt() : -1;
	const QString dir = i >= 0 && size_t(i) < mMedia.size()? QFileInfo(mMedia[i].path).absolutePath()
	                                                        : QString::fromUtf8(rsFiles->getDownloadDirectory().c_str());
	QDesktopServices::openUrl(QUrl::fromLocalFile(dir));
}

// Each film or series without a poster is looked up once, through Tor.
void SimpleMediaPage::lookUpPosters()
{
	for(int i = 0; i < mGrid->count() && mLookups < DOWNLOAD_WEB_LOOKUPS_AT_ONCE; ++i)
	{
		QListWidgetItem *it = mGrid->item(i);
		const QString name = it->data(ROLE_MEDIA_NAME).toString();
		if(name.length() < 3 || !mAsked.insert(name).second)
			continue;
		++mLookups;
		QPointer<SimpleMediaPage> self(this);
		webPoster(name, it->data(ROLE_MEDIA).toInt() < 0? "series" : "films", this, [self,name](const QPixmap& p)
		{
			if(!self)
				return;
			--self->mLookups;
			if(p.isNull() && refusedNames().erase(name))
				QTimer::singleShot(WEB_LOOKUP_PAUSE_MS, self, [self,name]()
				{ if(self) { self->mAsked.erase(name); self->lookUpPosters(); } });
			if(!p.isNull() && self->mSeries.isEmpty())
				self->fill();	// the picture is kept: shown from there
			else
				self->lookUpPosters();
		});
	}
}

/******************************************************************************/
/*                      Search: the films with a given name                   */
/******************************************************************************/

// Words to compare or to search: lower case, no accent, no punctuation.
static QStringList plainWords(const QString& text)
{
	QString out;
	for(const QChar c: text.normalized(QString::NormalizationForm_D).toLower())
		if(c.isLetterOrNumber())
			out += c;
		else if(c.category() != QChar::Mark_NonSpacing)
			out += ' ';
	return out.split(' ', Qt::SkipEmptyParts);
}

// For a search among file names, which have the accents or not: they are kept.
static QString plainWordsKeepingAccents(const QString& text)
{
	QString out;
	for(const QChar c: text.toLower())
		out += c.isLetterOrNumber()? c : QChar(' ');
	return out.simplified();
}

static bool hasWords(const QString& text, const QStringList& words)
{
	const QString t = plainWords(text).join(' ');
	for(const QString& w: words)
		if(!t.contains(w))
			return false;
	return !words.isEmpty();
}

static QString withoutBrackets(QString title)
{
	title.remove(QRegularExpression("\\s*\\([^)]*\\)"));
	return title.trimmed();
}

QString SimpleSearchPage::Film::title(bool french) const
{
	return withoutBrackets((french && !fr.isEmpty()) || en.isEmpty()? fr : en);
}

void SimpleSearchPage::askFilms(const QString& lang, const QString& query)
{
	// One question gives the titles, the years, the addresses of the posters and the titles in the other language.
	QStringList words;
	// Without quotes: "amant" also finds "Les Amants du Pont-Neuf" and "L'Amant".
	for(const QString& w: plainWordsKeepingAccents(query).split(' ', Qt::SkipEmptyParts))
		words << "intitle:" + w;
	const QString infobox = mKind == "films"? (lang == "en"? QString("Infobox film") : QString::fromUtf8("Infobox Cinéma (film)"))
	                                        : (lang == "en"? QString("Infobox television") : QString::fromUtf8("Infobox Série télévisée"));
	const std::vector<std::pair<QString,QString>> items = {
		{ "action", "query" }, { "format", "json" }, { "generator", "search" },
		{ "gsrsearch", words.join(' ') + " hastemplate:\"" + infobox + "\"" }, { "gsrlimit", "50" },
		{ "prop", "pageimages|description|langlinks" }, { "piprop", "thumbnail" }, { "pithumbsize", "300" },
		{ "pilimit", "50" }, { "pilicense", "any" }, { "lllang", lang == "en"? "fr" : "en" }, { "lllimit", "50" } };
	QUrl url(QString("https://%1.wikipedia.org/w/api.php").arg(lang));
	QUrlQuery q;
	for(const auto& i: items)
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);

	const uint32_t films_id = mFilmsCount;
	torGet(url, this, [this,lang,films_id](const QByteArray& page_list)
	{
		if(mFilmsCount == films_id)
			addFilms(lang, page_list);
	});
}

void SimpleSearchPage::addFilms(const QString& lang, const QByteArray& page_list)
{
	--mPending;
	if(page_list.isEmpty())
		mFilmsRefused = true;

	const QStringList wanted = plainWords(mQuery->text());
	static const QRegularExpression year("\\b(18|19|20)\\d{2}\\b");
	std::vector<std::pair<int,Film>> found;
	const QJsonObject pages = QJsonDocument::fromJson(page_list).object()["query"].toObject()["pages"].toObject();
	for(const QJsonValue& v: pages)
	{
		const QJsonObject page = v.toObject();
		const QString title = page["title"].toString();
		const QString other = page["langlinks"].toArray().first().toObject()["*"].toString();
		// Wikipedia also gives pages found by a former or alternative name: only the ones with the words.
		if(!hasWords(title, wanted) && !hasWords(other, wanted))
			continue;
		Film f;
		f.en = lang == "en"? title : other;
		f.fr = lang == "en"? other : title;
		f.year = year.match(page["description"].toString()).captured(0);
		if(f.year.isEmpty())
			f.year = year.match(title.mid(title.indexOf('(') + 1)).captured(0);
		const QJsonObject thumb = page["thumbnail"].toObject();
		f.picture = thumb["source"].toString();
		f.wide = thumb["width"].toInt() >= thumb["height"].toInt() && !f.picture.isEmpty();
		found.push_back({ page["index"].toInt(), f });
	}
	std::sort(found.begin(), found.end(), [](const std::pair<int,Film>& a, const std::pair<int,Film>& b) { return a.first < b.first; });

	for(const auto& n: found)
	{
		const Film& f = n.second;
		auto same = std::find_if(mFilms.begin(), mFilms.end(), [&f](const Film& o)
		{ return (!f.en.isEmpty() && o.en == f.en) || (!f.fr.isEmpty() && o.fr == f.fr); });
		if(same == mFilms.end())
			mFilms.push_back(f);
		else
		{
			if(same->en.isEmpty()) same->en = f.en;
			if(same->fr.isEmpty()) same->fr = f.fr;
			if(same->year.isEmpty()) same->year = f.year;
			// The English page has the poster, the French one often the title only.
			if(!f.picture.isEmpty() && (same->picture.isEmpty() || lang == "en") && same->data.isEmpty())
			{
				same->picture = f.picture;
				same->wide = f.wide;
			}
		}
	}
	RsInfo() << "Film search: " << lang.toStdString() << ".wikipedia.org " << (page_list.isEmpty()? "refused" : "answered")
	         << ", " << found.size() << " kept of " << pages.size();

	if(!mFilms.empty())
	{
		showFilms();
		fetchPosters();
		if(mPending == 0)
			askEnglishPosters();
	}
	else if(mPending == 0)
		filmsFailed(mFilmsRefused? tr("Wikipedia does not answer: here are the files with these words.") :
		            mKind == "films"? tr("No film with this name on Wikipedia: here are the files with these words.")
		                            : tr("No series with this name on Wikipedia: here are the files with these words."));
}

// In the language of RetroShare, or in the other one when that is where the words typed are.
QString SimpleSearchPage::shownTitle(const Film& f) const
{
	const bool french = Settings->getLanguageCode() == "fr";
	const QStringList typed = plainWords(mQuery->text());
	const QString other = f.title(!french);
	return !hasWords(f.title(french), typed) && hasWords(other, typed)? other : f.title(french);
}

// Always of the size of a poster: a wide picture in the middle of a card.
QPixmap SimpleSearchPage::posterOfFilm(const Film& f) const
{
	QPixmap p;
	if(!p.loadFromData(f.data))
		return drawnPoster(shownTitle(f));
	QPixmap card(POSTER_SIZE);
	// Title-only pictures are drawn for a white page: black on nothing would not show on a dark card.
	card.fill(p.hasAlphaChannel() && p.width() > p.height()? QColor("#D9DCE2") : QColor("#0B0D11"));
	const QPixmap in = p.scaled(POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation);
	QPainter painter(&card);
	painter.drawPixmap((card.width() - in.width()) / 2, (card.height() - in.height()) / 2, in);
	return card;
}

// The French Wikipedia has hardly any poster: the ones of the films it found are asked to their English pages, all
// at once; a followed channel may have the others.
void SimpleSearchPage::askEnglishPosters()
{
	QStringList titles;
	for(Film& f: mFilms)
	{
		if(f.asked || !f.picture.isEmpty() || !f.data.isEmpty())
			continue;
		f.asked = true;
		for(const QString& t: { f.fr, f.en })
		{
			auto known = posterIndex().byName.find(seriesKey(withoutBrackets(t)));
			if(f.data.isEmpty() && !t.isEmpty() && known != posterIndex().byName.end())
				f.data = known->second;
		}
		if(f.data.isEmpty() && !f.en.isEmpty() && titles.size() < 50)
			titles << f.en;
	}
	showFilms();
	if(titles.isEmpty())
		return;

	QUrl url("https://en.wikipedia.org/w/api.php");
	QUrlQuery q;
	for(const auto& i: std::vector<std::pair<QString,QString>>{ { "action", "query" }, { "format", "json" },
	        { "redirects", "1" }, { "prop", "pageimages" }, { "piprop", "thumbnail" }, { "pithumbsize", "300" },
	        { "pilimit", "50" }, { "pilicense", "any" }, { "titles", titles.join('|') } })
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);

	const uint32_t films_id = mFilmsCount;
	torGet(url, this, [this,films_id](const QByteArray& page_list)
	{
		if(mFilmsCount != films_id)
			return;
		const QJsonObject query = QJsonDocument::fromJson(page_list).object()["query"].toObject();
		std::map<QString,QString> old_name;	// of a page that moved
		for(const QJsonValue& v: query["redirects"].toArray())
			old_name[v.toObject()["to"].toString()] = v.toObject()["from"].toString();
		for(const QJsonValue& v: query["pages"].toObject())
		{
			const QString title = v.toObject()["title"].toString();
			const QJsonObject thumb = v.toObject()["thumbnail"].toObject();
			if(thumb.isEmpty())
				continue;
			for(Film& f: mFilms)
				if(f.picture.isEmpty() && f.data.isEmpty() && (f.en == title || (old_name.count(title) && f.en == old_name[title])))
				{
					f.picture = thumb["source"].toString();
					f.wide = thumb["width"].toInt() >= thumb["height"].toInt();
				}
		}
		fetchPosters();
	});
}

// The main picture of some pages is the title alone, the poster is further down: the picture that is higher than
// wide, small (a poster under copyright is kept small there) and named after the film.
void SimpleSearchPage::findPosterOnPage(size_t film)
{
	mFilms[film].wide = false;	// asked
	if(mFilms[film].en.isEmpty())
		return;
	const QString title_only = mFilms[film].picture;	// kept for the case where there is nothing better
	mFilms[film].picture.clear();
	QUrl url("https://en.wikipedia.org/w/api.php");
	QUrlQuery q;
	for(const auto& i: std::vector<std::pair<QString,QString>>{ { "action", "query" }, { "format", "json" },
	        { "generator", "images" }, { "gimlimit", "50" }, { "prop", "imageinfo" }, { "iiprop", "url|size" },
	        { "iiurlwidth", "300" }, { "redirects", "1" }, { "titles", mFilms[film].en } })
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);

	const uint32_t films_id = mFilmsCount;
	torGet(url, this, [this,film,films_id,title_only](const QByteArray& page)
	{
		if(mFilmsCount != films_id)
			return;
		const QStringList words = plainWords(withoutBrackets(mFilms[film].en));
		const QJsonObject pictures = QJsonDocument::fromJson(page).object()["query"].toObject()["pages"].toObject();
		for(const QJsonValue& v: pictures)
		{
			const QJsonObject info = v.toObject()["imageinfo"].toArray().first().toObject();
			const int w = info["width"].toInt(), h = info["height"].toInt();
			if(w < 150 || w > 500 || 5 * h < 6 * w || !hasWords(v.toObject()["title"].toString(), words))
				continue;
			const QString small = info["thumburl"].toString();
			mFilms[film].picture = small.isEmpty()? info["url"].toString() : small;
			fetchPosters();
			return;
		}
		if(mFilms[film].picture.isEmpty())
			mFilms[film].picture = title_only;
		fetchPosters();
	});
}

void SimpleSearchPage::showFilms()
{
	// The nearest to the words typed first: "L'Amant" before "Les Maris, les Femmes, les Amants".
	const QStringList typed = plainWords(mQuery->text());
	static const QStringList articles = { "the", "a", "an", "le", "la", "les", "un", "une", "l" };
	std::vector<std::pair<int,int>> order;
	for(size_t i = 0; i < mFilms.size(); ++i)
	{
		int extra = 0;
		for(const QString& w: plainWords(shownTitle(mFilms[i])))
			extra += typed.contains(w)? 0 : articles.contains(w)? 0 : 1;
		order.push_back({ extra, int(i) });
	}
	std::stable_sort(order.begin(), order.end(), [](const std::pair<int,int>& a, const std::pair<int,int>& b) { return a.first < b.first; });

	mGrid->clear();
	for(const auto& o: order)
	{
		const int i = o.second;
		const Film& f = mFilms[i];
		QListWidgetItem *it = new QListWidgetItem(QIcon(posterOfFilm(f)), shownTitle(f) + (f.year.isEmpty()? QString() : " (" + f.year + ")"));
		it->setData(Qt::UserRole, i);
		it->setSizeHint(mGrid->gridSize());	// room for two lines of title, whatever the first film's needs
		it->setToolTip(f.title(false) + (f.fr.isEmpty() || f.title(true) == f.title(false)? QString() : "\n" + f.title(true)));
		mGrid->addItem(it);
	}
	if(mFilm < 0)
		mInfo->setText((mKind == "films"? tr("%1 films. Click one to see its files.") : tr("%1 series. Click one to see its files.")).arg(mFilms.size()));
}

void SimpleSearchPage::fetchPosters()
{
	static const int AT_ONCE = 3;
	for(size_t i = 0; i < mFilms.size(); ++i)
		if(mFilms[i].wide)
			findPosterOnPage(i);
	for(size_t i = 0; i < mFilms.size() && mPosterDownloads < AT_ONCE; ++i)
	{
		if(mFilms[i].picture.isEmpty() || !mFilms[i].data.isEmpty())
			continue;
		const QString address = mFilms[i].picture;
		const QString kept = webPosterFile("film" + QString::fromLatin1(QCryptographicHash::hash(address.toUtf8(), QCryptographicHash::Sha1).toHex()));
		mFilms[i].picture.clear();	// asked
		mFilms[i].asked = true;

		auto show = [this,i](const QByteArray& data)
		{
			QPixmap p;
			if(!p.loadFromData(data))
				return false;
			mFilms[i].data = data;
			for(int row = 0; row < mGrid->count(); ++row)
				if(mGrid->item(row)->data(Qt::UserRole).toInt() == int(i))
					mGrid->item(row)->setIcon(QIcon(posterOfFilm(mFilms[i])));
			if(mFilm == int(i))
				mFilmPoster->setPixmap(posterOfFilm(mFilms[i]));
			return true;
		};
		QFile f(kept);
		if(f.open(QIODevice::ReadOnly) && show(f.readAll()))
			continue;

		++mPosterDownloads;
		const uint32_t films_id = mFilmsCount;
		torGet(QUrl(address), this, [this,show,kept,films_id](const QByteArray& data)
		{
			if(mFilmsCount != films_id)
				return;	// another search, which counts its own downloads
			--mPosterDownloads;
			if(show(data))
			{
				QFile f(kept);
				if(f.open(QIODevice::WriteOnly))
					f.write(data);
			}
			fetchPosters();
		});
	}
}

void SimpleSearchPage::filmsFailed(const QString& why)
{
	++mFilmsCount;	// a late answer does not replace the files
	searchFiles({ mQuery->text().simplified() });
	mInfo->setText(why);
}

void SimpleSearchPage::openFilm(QListWidgetItem *item)
{
	const int i = item? item->data(Qt::UserRole).toInt() : -1;
	if(i < 0 || size_t(i) >= mFilms.size())
		return;
	mFilm = i;
	const Film& f = mFilms[i];
	const QString shown = shownTitle(f);
	mFilmPoster->setPixmap(posterOfFilm(f));
	mFilmPoster->show();
	mFilmTitle->setText(f.year.isEmpty()? shown : shown + " (" + f.year + ")");
	mBack->show();

	// File names have either title, seldom the article.
	static const QRegularExpression article("^(the|a|an|le|la|les|un|une|l) ");
	QStringList queries;
	for(const QString& t: { f.en, f.fr })
	{
		QString q = plainWordsKeepingAccents(withoutBrackets(t));
		q.remove(article);
		if(!q.isEmpty() && !queries.contains(q))
			queries << q;
	}
	// Episodes in their order; the files of a film by their sources.
	if(mKind == "series")
		mResults->sortByColumn(SEARCH_COL_NAME, Qt::AscendingOrder);
	else
		mResults->sortByColumn(SEARCH_COL_SOURCES, Qt::DescendingOrder);
	searchFiles(queries);
}

void SimpleSearchPage::backToFilms()
{
	++mSearchCount;
	mRequests.clear();
	mRetryTimer->stop();
	mQueries.clear();
	mFilm = -1;
	mHidden.clear();
	mOthers->hide();
	mBack->hide();
	mFilmPoster->hide();
	mFilmTitle->clear();
	mViews->setCurrentIndex(0);
	showFilms();
	fetchPosters();
}

// Its title and nothing more, or its title and its year: "Matrix Reloaded 2003" is not "The Matrix" (1999).
bool SimpleSearchPage::isFileOfFilm(const QString& file) const
{
	if(!isVideo(file))
		return false;
	const Film& f = mFilms[mFilm];
	const QString name = searchNameOf(file, nullptr);

	// A film's file that has another year is another film: "Matrix [4] Resurrections (2021)" is not "The Matrix"
	// (1999). One year apart is the same: made one year, shown the next.
	if(mKind == "films" && !f.year.isEmpty())
	{
		static const QRegularExpression year("(?<!\\d)(19|20)\\d{2}(?![\\dp])");
		QRegularExpressionMatchIterator it = year.globalMatch(file);
		bool any = false, right = false;
		while(it.hasNext())
		{
			const int y = it.next().captured(0).toInt();
			any = true;
			right = right || qAbs(y - f.year.toInt()) <= 1;
		}
		if(any && !right && !withoutBrackets(f.en).contains(QRegularExpression("\\d{4}")))
			return false;
	}
	static const QRegularExpression episode("S\\d{1,2}[ ._-]*E\\d{1,3}|\\d{1,2}x\\d{2}|saison|season|int.grale|complete|episode|.pisode",
	                                        QRegularExpression::CaseInsensitiveOption);
	static const QStringList articles = { "the", "a", "an", "le", "la", "les", "un", "une", "l" };
	for(const QString& t: { withoutBrackets(f.en), withoutBrackets(f.fr) })
	{
		if(t.isEmpty())
			continue;
		if(sameTitle(name, t))
			return true;
		QStringList words = plainWords(t);
		if(words.size() > 1 && articles.contains(words.front()))
			words.removeFirst();
		// Whole words: "Andor" is not in "Pandora".
		const QStringList in_file = plainWords(file);
		bool all = !words.isEmpty();
		for(const QString& w: words)
			all = all && in_file.contains(w);
		if(!all)
			continue;
		if(mKind == "series"? episode.match(file).hasMatch() : (!f.year.isEmpty() && file.contains(f.year)))
			return true;
	}
	return false;
}

void SimpleSearchPage::showCount()
{
	const int files = mResults->topLevelItemCount();
	std::set<RsFileHash> others;
	for(const Found& o: mHidden)
		others.insert(o.hash);

	if(files)
		mInfo->setText(tr("%1 files found. Double-click one, or select it and press Download.").arg(files));
	else if(!others.empty())
		mInfo->setText(tr("No file with exactly this title so far."));
	mOthers->setText(tr("Show %1 other files with these words").arg(others.size()));
	mOthers->setVisible(!others.empty());
}

void SimpleSearchPage::showOthers()
{
	const std::vector<Found> others = mHidden;
	mHidden.clear();
	for(const Found& o: others)
		addResult(o.hash, o.name, o.size, o.query);
	showCount();
}

void SimpleNewsPage::open(QListWidgetItem *item)
{
	if(!item)
		return;
	const QString series = item->data(Qt::UserRole + 1).toString();
	if(!series.isEmpty())
		openSeries(series);
	else
		openPost(item->data(Qt::UserRole).toInt());
}

// The posts of one series, by season, then by date; double-click one to see it and download it.
void SimpleNewsPage::openSeries(const QString& key)
{
	auto found = mSeries.find(key);
	if(found == mSeries.end())
		return;
	std::vector<std::pair<int,int>> rows;	// season, post
	for(int i: found->second)
	{
		int season = seasonOf(mPosts[i].title, mPosts[i].text);
		if(!season)
		{
			const std::set<int> fromFiles = seasonsOfFiles(mPosts[i].fileNames);
			if(!fromFiles.empty())
				season = *fromFiles.begin();
		}
		rows.push_back({ season, i });
	}
	std::stable_sort(rows.begin(), rows.end(), [](const std::pair<int,int>& a, const std::pair<int,int>& b)
	{ return a.first < b.first; });

	QDialog d(this);
	d.setWindowTitle(mSeriesName[key]);
	d.setStyleSheet(SIMPLE_STYLE);
	d.resize(760, 480);
	QVBoxLayout *l = new QVBoxLayout(&d);
	l->addWidget(makeTitle(mSeriesName[key]));
	l->addWidget(makeHint(tr("Double-click a season to see it and download it.")));

	QTreeWidget *list = new QTreeWidget;
	list->setHeaderLabels({ tr("Season"), tr("Post"), tr("Channel"), tr("Date") });
	list->setRootIsDecorated(false);
	list->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	list->header()->setSectionResizeMode(1, QHeaderView::Stretch);
	for(const auto& r: rows)
	{
		const Post& p = mPosts[r.second];
		QTreeWidgetItem *it = new QTreeWidgetItem;
		it->setText(0, r.first? tr("Season %1").arg(r.first) : tr("-"));
		it->setText(1, p.title);
		it->setText(2, p.channel);
		it->setText(3, QDateTime::fromSecsSinceEpoch(p.publishTs).toString("yyyy-MM-dd"));
		it->setData(0, Qt::UserRole, r.second);
		list->addTopLevelItem(it);
	}
	l->addWidget(list, 1);
	QPushButton *close = new QPushButton(tr("Close"));
	QHBoxLayout *buttons = new QHBoxLayout;
	buttons->addStretch(1);
	buttons->addWidget(close);
	l->addLayout(buttons);

	connect(list, &QTreeWidget::itemDoubleClicked, &d, [this](QTreeWidgetItem *it, int) { openPost(it->data(0, Qt::UserRole).toInt()); });
	connect(close, SIGNAL(clicked()), &d, SLOT(accept()));
	d.exec();
}

void SimpleNewsPage::openPost(int i)
{
	if(i < 0 || size_t(i) >= mPosts.size())
		return;
	const Post& p = mPosts[i];

	QDialog d(this);
	d.setWindowTitle(p.title);
	d.setStyleSheet(SIMPLE_STYLE);
	d.resize(640, 520);
	QVBoxLayout *l = new QVBoxLayout(&d);

	QHBoxLayout *top = new QHBoxLayout;
	QLabel *poster = new QLabel;
	poster->setPixmap(posterOf(p));
	top->addWidget(poster);
	QVBoxLayout *right = new QVBoxLayout;
	right->addWidget(makeTitle(p.title));
	right->addWidget(makeHint(p.channel + " - " + QDateTime::fromSecsSinceEpoch(p.publishTs).toString(Qt::TextDate)));
	QTextBrowser *text = new QTextBrowser;
	text->setHtml(p.text);
	right->addWidget(text, 1);
	top->addLayout(right, 1);
	l->addLayout(top, 1);

	const std::vector<SimplePostFile> to_get = filesOfPost(p);
	uint64_t total = 0;
	QListWidget *files = new QListWidget;
	for(const SimplePostFile& f: to_get)
	{
		const std::string shown = f.folder.empty()? f.name : f.folder + "/" + f.name;
		files->addItem(QString::fromUtf8(shown.c_str()) + "  (" + misc::friendlyUnit(f.size) + ")");
		total += f.size;
	}
	files->setMaximumHeight(120);
	l->addWidget(files);

	QHBoxLayout *buttons = new QHBoxLayout;
	QLabel *state = makeHint(to_get.empty()? tr("No file in this post.") : tr("%1 files, %2").arg(to_get.size()).arg(misc::friendlyUnit(total)));
	QPushButton *dl = new QPushButton(tr("Download"));
	dl->setObjectName("primary");
	dl->setEnabled(!to_get.empty());
	QPushButton *close = new QPushButton(tr("Close"));
	buttons->addWidget(state, 1);
	buttons->addWidget(dl);
	buttons->addWidget(close);
	l->addLayout(buttons);

	const QByteArray picture = p.thumbnail;
	connect(dl, &QPushButton::clicked, &d, [to_get,state,dl,picture]()
	{
		int added = 0;
		const std::string base = rsFiles? rsFiles->getDownloadDirectory() : std::string();
		for(const SimplePostFile& f: to_get)
		{
			// The files of a collection go in its own folder, as in the classic interface.
			const std::string dest = f.folder.empty()? std::string() : base + "/" + f.folder;
			if(rsFiles && requestStreaming(f.name, f.hash, f.size, dest))
			{
				keepDownloadPoster(f.hash, picture, QString::fromUtf8(f.name.c_str()));
				++added;
			}
		}
		state->setText(SimpleNewsPage::tr("%1 files added to your downloads.").arg(added));
		dl->setEnabled(false);
	});
	connect(close, SIGNAL(clicked()), &d, SLOT(accept()));
	d.exec();
}

/******************************************************************************/
/*                                  Channels                                  */
/******************************************************************************/

static const int ROLE_CHANNEL_ID = Qt::UserRole;
static const int ROLE_FOLLOWED   = Qt::UserRole + 1;
static const int ROLE_CHANNEL_NAME = Qt::UserRole + 2;

SimpleChannelsPage::SimpleChannelsPage(QWidget *parent): QWidget(parent), mEventHandlerId(0), mLoading(false), mAgain(false)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("Channels")));
	mInfo = makeHint(tr("Channels are kept by contributors who post new releases. Follow one: its posts show in New releases."));
	l->addWidget(mInfo);

	mList = new QTreeWidget;
	mList->setColumnCount(5);
	mList->setHeaderLabels({ QString(), tr("Channel"), tr("Category"), tr("Latest post"), tr("Friends following") });
	mList->headerItem()->setToolTip(0, tr("Followed"));
	mList->setRootIsDecorated(false);
	mList->setUniformRowHeights(true);
	mList->setAllColumnsShowFocus(true);
	mList->header()->setStretchLastSection(false);
	mList->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	mList->header()->setSectionResizeMode(1, QHeaderView::Stretch);
	// Click a column title to sort by it; the order is kept.
	mList->setSortingEnabled(true);
	mList->sortByColumn(Settings->valueFromGroup("SimpleUi", "ChannelSortColumn", 0).toInt(),
	                    Qt::SortOrder(Settings->valueFromGroup("SimpleUi", "ChannelSortOrder", int(Qt::DescendingOrder)).toInt()));
	connect(mList->header(), SIGNAL(sortIndicatorChanged(int,Qt::SortOrder)), this, SLOT(sortChanged(int,Qt::SortOrder)));
	l->addWidget(mList, 1);

	QHBoxLayout *buttons = new QHBoxLayout;
	mCategory = new QComboBox;
	for(const QString& k: CATEGORY_KEYS)
		mCategory->addItem(categoryName(k), k);
	mCategory->setEnabled(false);
	mFollow = new QPushButton(tr("Follow"));
	mFollow->setObjectName("primary");
	mFollow->setEnabled(false);
	buttons->addWidget(makeHint(tr("Category:")));
	buttons->addWidget(mCategory);
	buttons->addStretch(1);
	buttons->addWidget(mFollow);
	l->addLayout(buttons);

	connect(mFollow, SIGNAL(clicked()), this, SLOT(toggleFollow()));
	connect(mCategory, SIGNAL(activated(int)), this, SLOT(categoryChanged(int)));
	connect(mList, SIGNAL(itemSelectionChanged()), this, SLOT(selectionChanged()));
	connect(mList, SIGNAL(itemDoubleClicked(QTreeWidgetItem*,int)), this, SLOT(toggleFollow()));

	mTimer = new QTimer(this);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(refresh()));
	mTimer->start(30000);

	mSoon = new QTimer(this);
	mSoon->setSingleShot(true);
	mSoon->setInterval(2000);
	connect(mSoon, SIGNAL(timeout()), this, SLOT(refresh()));
	mEventHandlerId = watchChannels(this, mSoon);
}

SimpleChannelsPage::~SimpleChannelsPage()
{
	if(rsEvents)
		rsEvents->unregisterEventsHandler(mEventHandlerId);
}

void SimpleChannelsPage::showEvent(QShowEvent *event)
{
	QWidget::showEvent(event);
	refresh();
}

void SimpleChannelsPage::refresh()
{
	if(!rsGxsChannels || !isVisible())
		return;
	if(mLoading)
	{
		mAgain = true;
		return;
	}

	mLoading = true;
	QPointer<SimpleChannelsPage> self(this);

	RsThread::async([self]()
	{
		std::list<RsGroupMetaData> channels;
		rsGxsChannels->getChannelsSummaries(channels);

		RsQThreadUtils::postToObject([self,channels]()
		{
			if(!self)
				return;
			self->mLoading = false;
			if(self->mAgain)
			{
				self->mAgain = false;
				self->mSoon->start();
			}
			self->mChannels.assign(channels.begin(), channels.end());
			self->fill();
		}, qApp);
	});
}

void SimpleChannelsPage::sortChanged(int column, Qt::SortOrder order)
{
	Settings->setValueToGroup("SimpleUi", "ChannelSortColumn", column);
	Settings->setValueToGroup("SimpleUi", "ChannelSortOrder", int(order));
}

// Sorts on a hidden key per column: dates and counts as numbers, names without case.
static const int ROLE_SORT = Qt::UserRole + 10;
class SimpleChannelItem: public QTreeWidgetItem
{
public:
	bool operator<(const QTreeWidgetItem& other) const override
	{
		const int c = treeWidget()? treeWidget()->sortColumn() : 0;
		const QVariant a = data(c, ROLE_SORT), b = other.data(c, ROLE_SORT);
		if(a != b)
			return (a.userType() == QMetaType::QString)? a.toString().compare(b.toString(), Qt::CaseInsensitive) < 0
			                                      : a.toLongLong() < b.toLongLong();
		// Ties: the most recent post first in the list, whatever the direction.
		const bool up = !treeWidget() || treeWidget()->header()->sortIndicatorOrder() == Qt::AscendingOrder;
		const qlonglong ta = data(3, ROLE_SORT).toLongLong(), tb = other.data(3, ROLE_SORT).toLongLong();
		return up? ta > tb : ta < tb;
	}
};

void SimpleChannelsPage::fill()
{
	const QString selected = mList->currentItem()? mList->currentItem()->data(0, ROLE_CHANNEL_ID).toString() : QString();
	int followed = 0;

	mList->setSortingEnabled(false);
	mList->clear();

	for(const RsGroupMetaData& g: mChannels)
	{
		const bool f = IS_GROUP_SUBSCRIBED(g.mSubscribeFlags);
		followed += f? 1 : 0;

		const QString id = QString::fromStdString(g.mGroupId.toStdString());
		const QString name = QString::fromUtf8(g.mGroupName.c_str());
		const QString category = categoryName(channelCategory(id, name));

		SimpleChannelItem *it = new SimpleChannelItem;
		it->setText(0, f? QString::fromUtf8("\u2713") : QString());
		it->setToolTip(0, f? tr("Followed") : QString());
		it->setData(0, ROLE_SORT, f? 1 : 0);
		it->setText(1, name);
		it->setData(1, ROLE_SORT, name);
		it->setText(2, category);
		it->setData(2, ROLE_SORT, category);
		it->setText(3, g.mLastPost? QDateTime::fromSecsSinceEpoch(g.mLastPost).toString("yyyy-MM-dd") : QString());
		it->setData(3, ROLE_SORT, qlonglong(g.mLastPost));
		it->setText(4, g.mPop? QString::number(g.mPop) : QString());
		it->setTextAlignment(4, Qt::AlignRight | Qt::AlignVCenter);
		it->setData(4, ROLE_SORT, qlonglong(g.mPop));

		it->setData(0, ROLE_CHANNEL_ID, id);
		it->setData(0, ROLE_CHANNEL_NAME, name);
		it->setData(0, ROLE_FOLLOWED, f);
		mList->addTopLevelItem(it);

		if(id == selected)
			mList->setCurrentItem(it);
	}
	mList->setSortingEnabled(true);

	mInfo->setText(mChannels.empty()?
	                   tr("No channel yet: channels come through your friends, wait a few minutes.") :
	                   tr("%1 channels known, %2 followed. Select one and press Follow; its posts show in New releases. "
	                      "Click a column title to sort.").arg(mChannels.size()).arg(followed));
	selectionChanged();
}

void SimpleChannelsPage::selectionChanged()
{
	QTreeWidgetItem *it = mList->currentItem();
	mFollow->setEnabled(it != nullptr);
	mFollow->setText(it && it->data(0, ROLE_FOLLOWED).toBool()? tr("Stop following") : tr("Follow"));

	mCategory->setEnabled(it != nullptr);
	if(it)
	{
		const QString cat = channelCategory(it->data(0, ROLE_CHANNEL_ID).toString(), it->data(0, ROLE_CHANNEL_NAME).toString());
		whileBlocking(mCategory)->setCurrentIndex(mCategory->findData(cat));
	}
}

void SimpleChannelsPage::categoryChanged(int index)
{
	QTreeWidgetItem *it = mList->currentItem();
	if(!it || index < 0)
		return;

	Settings->setValueToGroup("SimpleUi", "ChannelCategory/" + it->data(0, ROLE_CHANNEL_ID).toString(), mCategory->itemData(index).toString());
	fill();
}

void SimpleChannelsPage::toggleFollow()
{
	QTreeWidgetItem *it = mList->currentItem();
	if(!it || !rsGxsChannels)
		return;

	const RsGxsGroupId id(it->data(0, ROLE_CHANNEL_ID).toString().toStdString());
	const bool follow = !it->data(0, ROLE_FOLLOWED).toBool();
	mFollow->setEnabled(false);
	QPointer<SimpleChannelsPage> self(this);

	// Blocking call: off the GUI thread.
	RsThread::async([self,id,follow]()
	{
		// One year of posts, not RetroShare's default month: the channels that post less often would
		// stay empty. Set before subscribing, so the first request to friends asks for the whole year.
		if(follow && rsGxsChannels->getSyncPeriod(id) < SIMPLE_SYNC_PERIOD)
			rsGxsChannels->setSyncPeriod(id, SIMPLE_SYNC_PERIOD);
		rsGxsChannels->subscribeToChannel(id, follow);
		RsQThreadUtils::postToObject([self]() { if(self) self->refresh(); }, qApp);
	});
}

/******************************************************************************/
/*                                  Window                                    */
/******************************************************************************/

SimpleWindow::SimpleWindow(QWidget *parent): QMainWindow(parent)
{
	setWindowTitle(tr("RetroShare"));
	setStyleSheet(SIMPLE_STYLE);
	resize(1100, 720);

	QWidget *central = new QWidget;
	QHBoxLayout *h = new QHBoxLayout(central);
	h->setContentsMargins(0, 0, 0, 0);
	h->setSpacing(0);

	QWidget *side = new QWidget;
	QVBoxLayout *sl = new QVBoxLayout(side);
	sl->setContentsMargins(0, 0, 0, 0);

	mMenu = new QListWidget;
	mMenu->setObjectName("menu");
	mMenu->setFixedWidth(210);
	// Only pages that work: a page joins the menu when it is done.
	mMenu->addItems({ tr("New releases"), tr("Search"), tr("Downloads"), tr("Media"), tr("Friends"), tr("Channels") });
	sl->addWidget(mMenu, 1);

	QPushButton *classic = new QPushButton(tr("Classic interface"));
	classic->setToolTip(tr("Go back to the full RetroShare window"));
	sl->addWidget(classic);
	QPushButton *quit = new QPushButton(tr("Quit"));
	quit->setToolTip(tr("Stop RetroShare"));
	sl->addWidget(quit);
	connect(quit, SIGNAL(clicked()), this, SLOT(close()));	// the same question as the window's close button

	// The version, to copy in a report; the library's in the tooltip.
	QLabel *version = new QLabel(tr("Version %1").arg(RsApplication::retroshareVersion()));
	version->setStyleSheet("color: #7B8494; font-size: 9pt; padding: 2px 6px;");
	version->setAlignment(Qt::AlignCenter);
	version->setWordWrap(true);
	version->setFixedWidth(210);
	version->setTextInteractionFlags(Qt::TextSelectableByMouse);
	version->setToolTip(tr("Library: %1").arg(QString::fromUtf8(RsInit::libRetroShareVersion())));
	sl->addWidget(version);
	h->addWidget(side);

	mPages = new QStackedWidget;
	mPages->addWidget(new SimpleNewsPage);
	mPages->addWidget(new SimpleSearchPage);
	mPages->addWidget(new SimpleDownloadsPage);
	mPages->addWidget(new SimpleMediaPage);
	mPages->addWidget(new SimpleFriendsPage);
	mPages->addWidget(new SimpleChannelsPage);
	for(int i = 0; i < mPages->count(); ++i)
		mPages->widget(i)->setContentsMargins(24, 16, 24, 16);
	h->addWidget(mPages, 1);

	setCentralWidget(central);

	connect(mMenu, SIGNAL(currentRowChanged(int)), this, SLOT(showPage(int)));
	connect(classic, SIGNAL(clicked()), this, SLOT(backToClassic()));
	mMenu->setCurrentRow(0);
}

void SimpleWindow::showPage(int row)
{
	mPages->setCurrentIndex(row);

	// The pages refresh only while shown: refresh the one that appears at once.
	QWidget *page = mPages->currentWidget();
	if(page && page->metaObject()->indexOfSlot("refresh()") >= 0)
		QMetaObject::invokeMethod(page, "refresh", Qt::QueuedConnection);
}

void SimpleWindow::backToClassic()
{
	SimpleUi::leave();
}

void SimpleWindow::closeEvent(QCloseEvent *event)
{
	// No tray icon in the simple interface: closing the window quits RetroShare, as the user expects.
	// Its own question, not the classic one.
	event->ignore();

	if(QMessageBox::question(this, tr("Quit"), tr("Quit RetroShare? Your downloads stop until you start it again."))
	        == QMessageBox::Yes)
		QCoreApplication::quit();
}
