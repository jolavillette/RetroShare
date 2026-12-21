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
#include "util/misc.h"

#include "retroshare/rsfiles.h"
#include "retroshare/rspeers.h"
#include "retroshare/rsfriendserver.h"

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
QPushButton:disabled { color: #5B6372; }
QTreeWidget, QListWidget { background: #171A21; border: 1px solid #262C36; border-radius: 8px; }
QTreeWidget::item, QListWidget::item { padding: 4px; }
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

SimpleSearchPage::SimpleSearchPage(QWidget *parent): QWidget(parent), mSearchCount(0)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("Search")));
	l->addWidget(makeHint(tr("Type a few words: a film, a series, an album, a game, a program. "
	                         "The search goes through your friends, anonymously.")));

	QHBoxLayout *bar = new QHBoxLayout;
	mQuery = new QLineEdit;
	mQuery->setPlaceholderText(tr("What are you looking for?"));
	QPushButton *go = new QPushButton(tr("Search"));
	go->setObjectName("primary");
	bar->addWidget(mQuery, 1);
	bar->addWidget(go);
	l->addLayout(bar);

	mResults = new QTreeWidget;
	mResults->setHeaderLabels({ tr("Name"), tr("Size"), tr("Sources") });
	mResults->setRootIsDecorated(false);
	mResults->setSortingEnabled(true);
	mResults->sortByColumn(SEARCH_COL_SOURCES, Qt::DescendingOrder);
	mResults->header()->setSectionResizeMode(SEARCH_COL_NAME, QHeaderView::Stretch);
	l->addWidget(mResults, 1);

	QHBoxLayout *bottom = new QHBoxLayout;
	mInfo = makeHint(QString());
	QPushButton *dl = new QPushButton(tr("Download"));
	dl->setObjectName("primary");
	bottom->addWidget(mInfo, 1);
	bottom->addWidget(dl);
	l->addLayout(bottom);

	connect(go, SIGNAL(clicked()), this, SLOT(search()));
	connect(mQuery, SIGNAL(returnPressed()), this, SLOT(search()));
	connect(dl, SIGNAL(clicked()), this, SLOT(downloadSelected()));
	connect(mResults, SIGNAL(itemDoubleClicked(QTreeWidgetItem*,int)), this, SLOT(download(QTreeWidgetItem*)));
}

void SimpleSearchPage::search()
{
	const QString query = mQuery->text().trimmed();

	if(query.isEmpty() || !rsFiles)
		return;

	mResults->clear();
	mInfo->setText(tr("Searching... results arrive over a few minutes, as your friends answer."));

	const uint32_t search_id = ++mSearchCount;
	QPointer<SimpleSearchPage> self(this);

	// The callback runs on a RetroShare thread: hand the results over to the GUI thread.
	rsFiles->turtleSearchRequest(query.toUtf8().constData(),
	        [self,search_id](const std::vector<TurtleFileInfoV2>& results)
	{
		QMetaObject::invokeMethod(qApp, [self,search_id,results]()
		{
			if(!self || self->mSearchCount != search_id)
				return;

			for(const TurtleFileInfoV2& r: results)
				self->addResult(r.fHash, r.fName, r.fSize);

			self->mInfo->setText(tr("%1 files found. Double-click one, or select it and press Download.")
			                     .arg(self->mResults->topLevelItemCount()));
		}, Qt::QueuedConnection);
	}, 300);
}

void SimpleSearchPage::addResult(const RsFileHash& hash, const std::string& name, uint64_t size)
{
	const QString h = QString::fromStdString(hash.toStdString());

	// The same file from several sources: one row, more sources.
	for(int i = 0; i < mResults->topLevelItemCount(); ++i)
	{
		QTreeWidgetItem *it = mResults->topLevelItem(i);

		if(it->data(SEARCH_COL_NAME, ROLE_HASH).toString() == h)
		{
			it->setData(SEARCH_COL_SOURCES, Qt::DisplayRole, it->data(SEARCH_COL_SOURCES, Qt::DisplayRole).toInt() + 1);
			return;
		}
	}

	QTreeWidgetItem *it = new QTreeWidgetItem;
	it->setText(SEARCH_COL_NAME, QString::fromUtf8(name.c_str()));
	it->setData(SEARCH_COL_NAME, ROLE_HASH, h);
	it->setData(SEARCH_COL_NAME, ROLE_SIZE, QVariant::fromValue<qulonglong>(size));
	it->setText(SEARCH_COL_SIZE, misc::friendlyUnit(size));
	it->setData(SEARCH_COL_SOURCES, Qt::DisplayRole, 1);
	mResults->addTopLevelItem(it);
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

	if(rsFiles->FileRequest(name, hash, size, "", RS_FILE_REQ_ANONYMOUS_ROUTING, std::list<RsPeerId>()))
		mInfo->setText(tr("\"%1\" is in your downloads.").arg(item->text(SEARCH_COL_NAME)));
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

SimpleDownloadsPage::SimpleDownloadsPage(QWidget *parent): QWidget(parent)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("Downloads")));
	l->addWidget(makeHint(tr("You can close the window: downloads go on as long as RetroShare runs.")));

	mList = new QTreeWidget;
	mList->setHeaderLabels({ tr("Name"), tr("Progress"), tr("State") });
	mList->setRootIsDecorated(false);
	mList->header()->setSectionResizeMode(DL_COL_NAME, QHeaderView::Stretch);
	l->addWidget(mList, 1);

	QHBoxLayout *buttons = new QHBoxLayout;
	mPause = new QPushButton(tr("Pause"));
	mCancel = new QPushButton(tr("Cancel"));
	mOpen = new QPushButton(tr("Open the folder"));
	buttons->addStretch(1);
	buttons->addWidget(mPause);
	buttons->addWidget(mCancel);
	buttons->addWidget(mOpen);
	l->addLayout(buttons);

	connect(mPause, SIGNAL(clicked()), this, SLOT(pauseOrResume()));
	connect(mCancel, SIGNAL(clicked()), this, SLOT(cancel()));
	connect(mOpen, SIGNAL(clicked()), this, SLOT(openFolder()));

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
		it->setText(DL_COL_PROGRESS, tr("%1 % of %2").arg(percent).arg(misc::friendlyUnit(info.size)));
		it->setText(DL_COL_STATE, stateInWords(info));
		it->setData(DL_COL_STATE, Qt::UserRole, info.downloadStatus);
	}
	for(auto& r: rows)
		delete r.second;

	QTreeWidgetItem *cur = mList->currentItem();
	const uint32_t state = cur? cur->data(DL_COL_STATE, Qt::UserRole).toUInt() : FT_STATE_FAILED;
	mPause->setEnabled(cur && state != FT_STATE_COMPLETE);
	mPause->setText(state == FT_STATE_PAUSED? tr("Resume") : tr("Pause"));
	mCancel->setEnabled(cur && state != FT_STATE_COMPLETE);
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
	refresh();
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
	                         "When he pastes it in his RetroShare, you are friends.")));
	QHBoxLayout *own = new QHBoxLayout;
	mOwnInvite = new QLineEdit;
	mOwnInvite->setReadOnly(true);
	QPushButton *copy = new QPushButton(tr("Copy"));
	copy->setObjectName("primary");
	own->addWidget(mOwnInvite, 1);
	own->addWidget(copy);
	l->addLayout(own);

	l->addWidget(makeHint(tr("A friend sent you his? Paste it here.")));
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
	if(mOwnInvite->text().isEmpty() && rsPeers->getShortInvite(invite, rsPeers->getOwnId()))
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
		QMessageBox::information(this, tr("Friend added"), tr("Done: you will be connected as soon as he is online."));
	}
	else
		QMessageBox::warning(this, tr("Friend not added"), tr("This is not a RetroShare invite. Copy it again, whole."));

	refresh();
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
	mMenu->addItems({ tr("Search"), tr("Downloads"), tr("Friends"), tr("New releases"), tr("Library"),
	                  tr("Channels"), tr("Messages") });
	sl->addWidget(mMenu, 1);

	QPushButton *classic = new QPushButton(tr("Classic interface"));
	classic->setToolTip(tr("Go back to the full RetroShare window"));
	sl->addWidget(classic);
	h->addWidget(side);

	mPages = new QStackedWidget;
	mPages->addWidget(new SimpleSearchPage);
	mPages->addWidget(new SimpleDownloadsPage);
	mPages->addWidget(new SimpleFriendsPage);
	mPages->addWidget(comingSoon(tr("New releases"), tr("The posts of all your channels, with their posters, in one place.")));
	mPages->addWidget(comingSoon(tr("Library"), tr("Everything you downloaded, with its poster.")));
	mPages->addWidget(comingSoon(tr("Channels"), tr("Follow channels, publish your own releases.")));
	mPages->addWidget(comingSoon(tr("Messages"), tr("Private talks, encrypted end to end.")));
	for(int i = 0; i < mPages->count(); ++i)
		mPages->widget(i)->setContentsMargins(24, 16, 24, 16);
	h->addWidget(mPages, 1);

	setCentralWidget(central);

	connect(mMenu, SIGNAL(currentRowChanged(int)), this, SLOT(showPage(int)));
	connect(classic, SIGNAL(clicked()), this, SLOT(backToClassic()));
	mMenu->setCurrentRow(0);
}

QWidget *SimpleWindow::comingSoon(const QString& title, const QString& text)
{
	QWidget *w = new QWidget;
	QVBoxLayout *l = new QVBoxLayout(w);
	l->addWidget(makeTitle(title));
	l->addWidget(makeHint(text + "\n\n" + tr("Coming soon.")));
	l->addStretch(1);
	return w;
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
