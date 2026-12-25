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
#include "SimpleArchives.h"
#include "SimpleUnpack.h"

#include <QApplication>
#include <QClipboard>
#include <QCloseEvent>
#include <QDesktopServices>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLayout>
#include <QLineEdit>
#include <QListWidget>
#include <QLocale>
#include <QMenu>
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
#include <QFileDialog>
#include <QStorageInfo>
#include <QTemporaryFile>
#include <QDir>
#include <QDirIterator>
#include "util/RsFile.h"
#include <QScrollArea>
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
#include <QFontMetrics>

#include <QButtonGroup>
#include <QCheckBox>
#include <QCollator>
#include <QComboBox>
#include <QStyledItemDelegate>

#include "retroshare/rsfiles.h"
#include "retroshare/rsexpr.h"
#include "retroshare/rsgxschannels.h"
#include "retroshare/rsgxsflags.h"
#include "util/qtthreadsutils.h"
#include "util/rsthreads.h"

#include <QPainter>
#include <QMouseEvent>
#include <QKeyEvent>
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
// The number of this version of the simple interface, shown under the menu.
static const int SIMPLE_BUILD = 16;

static QStringList plainWords(const QString& text);
static bool hasWords(const QString& text, const QStringList& words);
static QString withoutBrackets(QString title);
static bool startPlayer(const QString& path, const QString& shown = QString());
static bool startPlayer(const QStringList& paths);
static std::string safeName(const std::string& name);
static bool episodeOf(const QString& file, int& season, int& episode);
static int seasonOf(const QString& title, const QString& text);
static QString searchNameOf(const QString& file_name, QString *kind);
static const int ROLE_COUNT = Qt::UserRole + 20;	// and the next ones: sources found by each query
static const QSize SEARCH_POSTER_SIZE(64, 64);	// square: a poster stands in it, a wide title logo stays readable
static QPixmap searchPosterFor(const QString& file_name, const RsFileHash& hash);
// Posters are looked up on the web for films and series only: a song or a source file may carry a film's name.
using SimpleMusic::isVideo;
// The poster of a download is kept in the profile, by file: it stays when the post or the search is gone.
static const QSize DOWNLOAD_POSTER_SIZE(64, 64);
static const int DOWNLOAD_WEB_LOOKUPS_AT_ONCE = 1;
static const int WEB_LOOKUP_PAUSE_MS = 30000;	// before asking again for a refused name
static std::set<QString>& refusedNames();
static QString downloadPosterFile(const RsFileHash& hash);
static void keepDownloadPoster(const RsFileHash& hash, const QByteArray& picture, const QString& file);
static QByteArray knownPosterFor(const QString& file_name, const RsFileHash& hash);
static QString webPosterFile(const QString& name);
// The key and kind of a file's film or series name, for the web lookup ("series" or "films").
static QString searchNameOf(const QString& file_name, QString *kind);
// Looks the name up on Wikipedia through Tor, once; calls back on the GUI thread with the poster.
static void webPoster(const QString& name, const QString& kind, QObject *context, std::function<void(const QPixmap&)> done);
static const int ROLE_POSTER_KEY = Qt::UserRole + 5;
static const int ROLE_POSTER_KIND = Qt::UserRole + 6;
static const int ROLE_HAS_POSTER = Qt::UserRole + 7;

// A click on a picture shows it large over the window. "at" gives the picture at a place of the widget, no data if
// there is none there; "wait" where a double click does something else.
struct ShownPicture { QByteArray data; QString name, kind; };	// name and kind: to look for a larger one, or empty
static void enlargeOnClick(QWidget *widget, bool wait, std::function<ShownPicture(const QPoint&)> at);
static void rememberSource(const QByteArray& picture, const QString& address);
static ShownPicture pictureOfFile(const QString& file_name, const RsFileHash& hash);
static QTreeWidgetItem *rowOfPicture(const QTreeWidget *list, int column, const QPoint& pos);
static void setPoster(QLabel *label, const QPixmap& shown, const QByteArray& picture)
{
	label->setPixmap(shown);
	label->setProperty("picture", picture);
	label->setCursor(picture.isEmpty()? Qt::ArrowCursor : Qt::PointingHandCursor);
}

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
QScrollArea#scroll, QScrollArea#scroll > QWidget > QWidget { background: transparent; }
QCheckBox { spacing: 10px; padding: 4px 0; }
QCheckBox::indicator { width: 16px; height: 16px; border: 2px solid #7B8494; border-radius: 5px; background: #1A1E26; }
QCheckBox::indicator:checked { border-color: #FF9F43; background: #FF9F43; }
QCheckBox:disabled { color: #5B6372; }
QCheckBox::indicator:disabled { border-color: #3A414D; }
QCheckBox::indicator:checked:disabled { background: #3A414D; }
QWidget { background: #0E1014; color: #ECEEF2; font-size: 11pt; }
QStackedWidget, QScrollArea#scroll { border: none; }
QScrollBar:vertical { background: transparent; border: none; width: 10px; margin: 0; }
QScrollBar::handle:vertical { background: #3A4352; border: none; border-radius: 5px; min-height: 30px; }
QScrollBar::handle:vertical:hover { background: #FF9F43; }
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0; border: none; }
QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical { background: transparent; }
QListWidget#menu { background: #13161C; border: none; border-right: 1px solid #222833; padding: 12px 8px; }
QListWidget#menu::item { padding: 10px 12px; border-radius: 8px; color: #A9B0BC; }
QListWidget#menu::item:selected { background: #222833; color: #ECEEF2; }
QLabel#title { font-size: 18pt; font-weight: bold; }
QLabel#hint { color: #A9B0BC; }
QLabel#hint:disabled { color: #5B6372; }
QLineEdit { background: #1A1E26; border: 1px solid #2A303B; border-radius: 8px; padding: 8px 10px; }
QLineEdit:disabled { background: #161920; color: #5B6372; }
QLineEdit:focus { border-color: #FF9F43; }
QPushButton { background: #262C36; border: none; border-radius: 8px; padding: 8px 16px; }
QPushButton:hover { background: #2F3744; }
QPushButton#primary { background: #FF9F43; color: #17120A; font-weight: bold; }
QTextBrowser#summary { background: transparent; border: none; color: #C9CFDA; }
QPushButton#row { background: #323B4A; border-radius: 6px; padding: 3px 10px; font-size: 10pt; }
QPushButton#row:hover { background: #FF9F43; color: #17120A; }
QPushButton#row[download_state="1"] { background: #5B3B1C; color: #FFC183; }
QPushButton#row[download_state="1"]:hover { background: #A33A3A; color: #FFFFFF; }
QPushButton#row[download_state="2"] { background: #23543A; color: #D8F5E4; }
QPushButton#side { background: transparent; color: #A9B0BC; text-align: left; padding: 10px 12px; margin: 0px 8px; }
QPushButton#side:hover, QPushButton#side:checked { background: #222833; color: #ECEEF2; }
QLabel#build { color: #6B7280; font-size: 11px; padding: 4px 20px 10px 20px; }
QWidget#rowButtons { background: transparent; }
QMenu { background: #1A1E26; border: 1px solid #2A303B; padding: 4px; }
QMenu::item { padding: 6px 18px; background: transparent; }
QMenu::item:selected { background: #FF9F43; color: #17120A; }
QPushButton:checked { background: #FF9F43; color: #17120A; }
QPushButton:disabled { color: #5B6372; }
QPushButton#primary:disabled { background: #262C36; color: #5B6372; }
QTreeWidget, QListWidget { background: #171A21; color: #ECEEF2; border: 1px solid #262C36; border-radius: 8px; }
QTreeWidget::item, QListWidget::item { padding: 4px; color: #ECEEF2; }
QTreeWidget::item:hover, QListWidget::item:hover { background: #1F242D; color: #ECEEF2; }
QTreeWidget::item:selected, QListWidget::item:selected { background: #2A303B; color: #ECEEF2; }
QComboBox { combobox-popup: 0; background: #1A1E26; border: 1px solid #2A303B; border-radius: 8px; padding: 6px 12px; min-width: 110px; }
QComboBox::drop-down { border: none; width: 28px; }
QComboBox::down-arrow { image: url(:/icons/png/down-arrow.png); width: 12px; height: 12px; }
QComboBox QAbstractItemView { background: #1A1E26; border: 1px solid #2A303B; outline: none; selection-background-color: #FF9F43; selection-color: #17120A; }
QComboBox QAbstractItemView::item { min-height: 30px; padding: 0px 10px; color: #ECEEF2; }
QComboBox QAbstractItemView::item:selected { background: #FF9F43; color: #17120A; }
QHeaderView::section { background: #13161C; color: #A9B0BC; border: none; padding: 6px; }
)";

// Its list opens under it, as a list: drawn as a menu over the button, the usual way of the Fusion style, its lines do not
// follow the style sheet.
// Where the downloads go, then where they went before: what is there is still in My media.
static QStringList mediaFolders()
{
	QStringList dirs;
	if(rsFiles)
		dirs << QDir(QString::fromUtf8(rsFiles->getDownloadDirectory().c_str())).absolutePath();
	for(const QString& d: Settings->valueFromGroup("SimpleUi", "FormerFolders", QStringList()).toStringList())
		if(!dirs.contains(d))
			dirs << d;
	return dirs;
}

static QComboBox *makeCombo()
{
	QComboBox *combo = new QComboBox;
	combo->setItemDelegate(new QStyledItemDelegate(combo));
	return combo;
}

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

// A button in the row itself, for the mouse not to travel to the bottom of the page. It does what the button of the
// page does: on the selected rows if this row is one of them, else on this row only.
static QPushButton *rowButton(QTreeWidgetItem *row, QPushButton *page_button, const QString& text)
{
	QPushButton *b = new QPushButton(text);
	b->setObjectName("row");
	b->setFocusPolicy(Qt::NoFocus);
	QObject::connect(b, &QPushButton::clicked, page_button, [row,page_button]()
	{
		QTreeWidget *list = row->treeWidget();
		if(!row->isSelected())
			list->setCurrentItem(row, 0, QItemSelectionModel::ClearAndSelect | QItemSelectionModel::Rows);
		page_button->click();
	});
	return b;
}

static const char *BUTTON_HASH = "file_hash";	// on a button that follows the state of a download; several with commas: an album
static const char *BUTTON_STATE = "download_state";	// 0 not asked, 1 downloading, 2 done, 3 already on this computer

static std::set<RsFileHash> downloadsNow()
{
	std::list<RsFileHash> hashes;
	if(rsFiles)
		rsFiles->FileDownloads(hashes);
	return std::set<RsFileHash>(hashes.begin(), hashes.end());
}

// Stops these downloads; asks first when something worth keeping has arrived. False if the user keeps them.
static bool cancelDownloads(QWidget *parent, const QStringList& hashes)
{
	uint64_t received = 0;
	QString name;
	std::vector<RsFileHash> running;
	for(const QString& h: hashes)
	{
		const RsFileHash hash(h.toStdString());
		FileInfo info;
		if(!rsFiles || !rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info) || info.downloadStatus == FT_STATE_COMPLETE)
			continue;
		received += info.transfered;
		name = QString::fromUtf8(info.fname.c_str());
		running.push_back(hash);
	}
	if(received > 20 * 1024 * 1024 && QMessageBox::question(parent, QObject::tr("Cancel the download"),
	       running.size() == 1? QObject::tr("Cancel \"%1\"? What was received is deleted.").arg(name)
	                          : QObject::tr("Cancel these %1 downloads? What was received is deleted.").arg(running.size())) != QMessageBox::Yes)
		return false;
	for(const RsFileHash& hash: running)
	{
		FileInfo info;
		if(rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info) && info.downloadStatus == FT_STATE_COMPLETE)
			continue;	// it ended meanwhile: kept
		rsFiles->FileCancel(hash);
		QFile::remove(downloadPosterFile(hash));
	}
	return true;
}

// Download, then Cancel while it comes, then Play: the button says what happens to its file.
static void showDownloadStates(QWidget *list, const std::set<RsFileHash>& downloads)
{
	for(QPushButton *b: list->findChildren<QPushButton*>())
	{
		const QString h = b->property(BUTTON_HASH).toString();
		if(h.isEmpty())
			continue;
		int state = b->property(BUTTON_STATE).toInt() == 3? 3 : 0;
		QString text = state == 3? QObject::tr("You have it") : QObject::tr("Download");
		const QStringList files = h.split(',');
		int there = 0, done = 0;
		bool playable = false;
		for(const QString& f: files)
		{
			const RsFileHash hash(f.toStdString());
			FileInfo info;
			if(!downloads.count(hash) || !rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
				continue;
			++there;
			done += info.downloadStatus == FT_STATE_COMPLETE;
			playable = playable || misc::isPreviewable(QFileInfo(QString::fromUtf8(info.fname.c_str())).suffix());
		}
		// Some of the songs only: the others can be asked. Unless this button has asked, it had some already then.
		if(there == files.size() || (there > done && b->property(BUTTON_STATE).toInt() == 1))
		{
			state = there == done? 2 : 1;
			text = state == 1? QObject::tr("Cancel") : playable? QObject::tr("Play") : QObject::tr("Done");
		}
		if(b->text() == text)
			continue;
		b->setText(text);
		b->setProperty(BUTTON_STATE, state);
		b->setEnabled(state != 3 && text != QObject::tr("Done"));
		b->style()->unpolish(b);
		b->style()->polish(b);
	}
}

// info: the line of the page that says what happened.
static QPushButton *downloadButton(QTreeWidgetItem *row, QPushButton *page_button, QLabel *info, const QString& hash)
{
	QPushButton *b = new QPushButton(QObject::tr("Download"));
	b->setObjectName("row");
	b->setFocusPolicy(Qt::NoFocus);
	b->setMinimumWidth(100);	// the row does not move when the text changes
	b->setProperty(BUTTON_HASH, hash);
	b->setProperty(BUTTON_STATE, 0);
	QObject::connect(b, &QPushButton::clicked, page_button, [row,page_button,info,b]()
	{
		QTreeWidget *list = row->treeWidget();
		const QString h = b->property(BUTTON_HASH).toString();
		const int state = b->property(BUTTON_STATE).toInt();
		if(state == 1)
		{
			if(cancelDownloads(list->window(), h.split(',')))
				info->setText(QObject::tr("The download is cancelled."));
		}
		else if(state == 2)
		{
			QStringList paths;
			for(const QString& f: h.split(','))
			{
				FileInfo info;
				if(rsFiles && rsFiles->FileDetails(RsFileHash(f.toStdString()), RS_FILE_HINTS_DOWNLOAD, info))
					paths << QString::fromUtf8(info.path.c_str());
			}
			startPlayer(paths);
		}
		else
		{
			if(!row->isSelected())
				list->setCurrentItem(row, 0, QItemSelectionModel::ClearAndSelect | QItemSelectionModel::Rows);
			page_button->click();
			const std::set<RsFileHash> now = downloadsNow();
			const QStringList files = h.split(',');
			const bool any = std::any_of(files.begin(), files.end(), [&now](const QString& f) { return now.count(RsFileHash(f.toStdString())) > 0; });
			b->setProperty(BUTTON_STATE, any? 1 : 3);	// 3, refused: the file is already here
		}
		showDownloadStates(list, downloadsNow());
	});
	return b;
}

static void setRowButtons(QTreeWidgetItem *row, int column, const QList<QPushButton*>& buttons)
{
	QWidget *w = new QWidget;
	w->setObjectName("rowButtons");
	QHBoxLayout *l = new QHBoxLayout(w);
	l->setContentsMargins(0, 0, 0, 0);
	l->setSpacing(6);
	for(QPushButton *b: buttons)
		l->addWidget(b);
	row->treeWidget()->setItemWidget(row, column, w);
	// Its size once it has the style sheet of the page, which it gets with its place in the list.
	for(QPushButton *b: buttons)
		b->ensurePolished();
	l->invalidate();
	row->setSizeHint(column, w->sizeHint() + QSize(10, 8));	// plus the padding of an item in SIMPLE_STYLE
}

// Buttons for the rows on screen only, made as they show: one in each row of a long list blocks the window.
static void setButtonsOnScreen(QTreeWidget *list, int column, std::function<QList<QPushButton*>(QTreeWidgetItem*)> buttons)
{
	QTimer *soon = new QTimer(list);
	soon->setSingleShot(true);
	soon->setInterval(30);
	QObject::connect(soon, &QTimer::timeout, list, [list,column,buttons]()
	{
		const QRect view = list->viewport()->rect();
		for(QTreeWidgetItem *it = list->itemAt(view.topLeft() + QPoint(1, 1));
		    it && list->visualItemRect(it).top() < view.bottom(); it = list->itemBelow(it))
			if(!list->itemWidget(it, column))
				setRowButtons(it, column, buttons(it));
	});
	QObject::connect(list->verticalScrollBar(), SIGNAL(valueChanged(int)), soon, SLOT(start()));
	QObject::connect(list->verticalScrollBar(), SIGNAL(rangeChanged(int,int)), soon, SLOT(start()));	// a resize too
	QObject::connect(list->model(), SIGNAL(rowsInserted(QModelIndex,int,int)), soon, SLOT(start()));
}

// The buttons of the page in a menu under the mouse; the right click has selected the row by then.
static void addMenu(QAbstractItemView *view, const QList<QPushButton*>& buttons, std::function<void(QMenu&)> more = nullptr)
{
	view->setContextMenuPolicy(Qt::CustomContextMenu);
	QObject::connect(view, &QWidget::customContextMenuRequested, view, [view,buttons,more](const QPoint& pos)
	{
		if(!view->indexAt(pos).isValid())
			return;
		QMenu menu(view);
		for(QPushButton *b: buttons)
			if(b->isEnabled())
				QObject::connect(menu.addAction(b->text()), &QAction::triggered, b, &QPushButton::click);
		if(more)
			more(menu);
		if(!menu.isEmpty())
			menu.exec(view->viewport()->mapToGlobal(pos));
	});
}

namespace
{
/** Puts the buttons side by side and goes to the next row when the width is used up. */
class RowsLayout: public QLayout
{
public:
	RowsLayout(QWidget *parent, int gap): QLayout(parent), mGap(gap) { setContentsMargins(0, 0, 0, 0); }
	~RowsLayout() override { qDeleteAll(mItems); }

	void addItem(QLayoutItem *item) override { mItems.append(item); }
	int count() const override { return mItems.size(); }
	QLayoutItem *itemAt(int i) const override { return mItems.value(i, nullptr); }
	QLayoutItem *takeAt(int i) override { return i >= 0 && i < mItems.size() ? mItems.takeAt(i) : nullptr; }
	Qt::Orientations expandingDirections() const override { return Qt::Horizontal; }
	bool hasHeightForWidth() const override { return true; }
	int heightForWidth(int width) const override { return place(QRect(0, 0, width, 0), false); }
	QSize sizeHint() const override { return minimumSize(); }

	QSize minimumSize() const override
	{
		QSize size;
		for(const QLayoutItem *item: mItems)
			size = size.expandedTo(item->minimumSize());
		return size;
	}

	void setGeometry(const QRect& rect) override
	{
		QLayout::setGeometry(rect);
		place(rect, true);
	}

private:
	/** The height used by the rows; the items are moved only if move is set. */
	int place(const QRect& rect, bool move) const
	{
		int x = rect.x(), y = rect.y(), rowHeight = 0;
		for(QLayoutItem *item: mItems)
		{
			if(item->isEmpty())
				continue;
			const QSize size = item->sizeHint();
			if(rowHeight > 0 && x + size.width() > rect.x() + rect.width())
			{
				x = rect.x();
				y += rowHeight + mGap;
				rowHeight = 0;
			}
			if(move)
				item->setGeometry(QRect(QPoint(x, y), size));
			x += size.width() + mGap;
			rowHeight = qMax(rowHeight, size.height());
		}
		return y + rowHeight - rect.y();
	}

	QList<QLayoutItem*> mItems;
	int mGap;
};
}

/******************************************************************************/
/*                                  Search                                    */
/******************************************************************************/

// A season of a series in the search page. A row is an episode, with its best file; under it, all its files.
enum { EP_COL_NAME = 0, EP_COL_FILE = 1, EP_COL_SIZE = 2, EP_COL_SOURCES = 3, EP_COL_GET = 4 };
static const int ALBUM_COPIES = 0;	// of an album: the files made together, as a "season" before its songs
static const int SEASON_OTHER = 1000;	// files whose name gives no season: after all the seasons
static const int LONGEST_SONG = 300;	// pixels: the other columns need their place
static const int ROLE_EPISODE_KEY = Qt::UserRole + 30;
static const int ROLE_EPISODE_FILES = Qt::UserRole + 31;	// number of files the buttons of the row were made for, plus 1
static const QSize DETAILS_POSTER_SIZE(121, 170);

enum { SEARCH_COL_NAME = 0, SEARCH_COL_SIZE = 1, SEARCH_COL_SOURCES = 2, SEARCH_COL_GET = 3 };
static const int KEEP_SEARCH_SECONDS = 15 * 60;
static const int ROLE_HASH = Qt::UserRole;
static const int ROLE_SIZE = Qt::UserRole + 1;

SimpleSearchPage::SimpleSearchPage(QWidget *parent): QWidget(parent), mKind("all"), mAllFiles(false), mFilm(-1), mFilmsCount(0), mPending(0),
    mPosterDownloads(0), mFilmsRefused(false), mSearchCount(0), mEventHandlerId(0), mSends(0), mInFlight(0),
    mSeason(SEASON_OTHER), mSeasonChosen(false), mDetailsCount(0), mTmdbId(0)
{
	mButtonsTimer = new QTimer(this);
	mButtonsTimer->setSingleShot(true);
	mButtonsTimer->setInterval(30);

	QVBoxLayout *l = new QVBoxLayout(this);

	QHBoxLayout *bar = new QHBoxLayout;
	mQuery = new QLineEdit;
	mQuery->setPlaceholderText(tr("A film, a series, music..."));
	mQuery->setClearButtonEnabled(true);
	QPushButton *go = new QPushButton(tr("Search"));
	go->setObjectName("primary");
	bar->addWidget(mQuery, 1);
	bar->addWidget(go);
	l->addLayout(bar);

	QHBoxLayout *kinds = new QHBoxLayout;
	QButtonGroup *group = new QButtonGroup(this);
	for(const auto& k: std::vector<std::pair<QString,QString>>{ { "all", tr("All") }, { "films", tr("Films") },
	             { "series", tr("Series") }, { "music", tr("Music") }, { "software", tr("Software") }, { "games", tr("Games") },
	             { "other", tr("Other") } })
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
			mNews->setKind(kind);
			search();
		});
	}
	mBack = new QPushButton(tr("Back"));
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
	mResults->setHeaderLabels({ tr("Name"), tr("Size"), tr("Sources"), QString() });
	mResults->setRootIsDecorated(false);
	mResults->setSelectionMode(QAbstractItemView::ExtendedSelection);
	mResults->setSortingEnabled(true);
	mResults->sortByColumn(SEARCH_COL_SOURCES, Qt::DescendingOrder);
	mResults->header()->setStretchLastSection(false);
	mResults->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	mResults->header()->setSectionResizeMode(SEARCH_COL_NAME, QHeaderView::Stretch);
	mResults->header()->moveSection(SEARCH_COL_GET, 0);	// beside the name
	// Thousands of rows: measure the ones on screen only.
	mResults->setUniformRowHeights(true);
	mResults->header()->setResizeContentsPrecision(0);
	mResults->setIconSize(SEARCH_POSTER_SIZE);
	mViews = new QStackedWidget;
	mViews->addWidget(mGrid);
	QWidget *files = new QWidget;
	QVBoxLayout *under = new QVBoxLayout(files);
	under->setContentsMargins(0, 0, 0, 0);

	// The film or the series: poster, facts, summary.
	mDetails = new QWidget;
	QHBoxLayout *beside = new QHBoxLayout(mDetails);
	beside->setContentsMargins(0, 0, 0, 0);
	beside->setSpacing(14);
	mFilmPoster = new QLabel;
	mFilmPoster->setAlignment(Qt::AlignTop);
	beside->addWidget(mFilmPoster);
	enlargeOnClick(mFilmPoster, false, [this](const QPoint&)
	{
		if(mFilm < 0)
			return ShownPicture();
		const Film& f = mFilms[mFilm];
		return ShownPicture{ mFilmPoster->property("picture").toByteArray(), withoutBrackets(f.fr.isEmpty()? f.en : f.fr), f.series? "series" : "films" };
	});
	QVBoxLayout *about = new QVBoxLayout;
	mFacts = new QLabel;
	mFacts->setTextFormat(Qt::PlainText);
	mFacts->setWordWrap(true);
	mSummary = new QTextBrowser;
	mSummary->setFrameShape(QFrame::NoFrame);
	mSummary->setObjectName("summary");
	about->addWidget(mFacts);
	about->addWidget(mSummary, 1);
	beside->addLayout(about, 1);
	mDetails->setFixedHeight(DETAILS_POSTER_SIZE.height());
	mDetails->hide();
	under->addWidget(mDetails);

	// A series: its seasons, then the episodes of the one chosen.
	mSeasonBar = new QWidget;
	QHBoxLayout *seasons = new QHBoxLayout(mSeasonBar);
	seasons->setContentsMargins(0, 0, 0, 0);
	mSeasonButtons = new QWidget;
	new RowsLayout(mSeasonButtons, 6);
	mGetSeason = new QPushButton;
	mGetSeason->hide();
	seasons->addWidget(mSeasonButtons, 1);
	seasons->addWidget(mGetSeason, 0, Qt::AlignTop);
	mSeasonBar->hide();
	under->addWidget(mSeasonBar);
	connect(mGetSeason, SIGNAL(clicked()), this, SLOT(downloadSeason()));

	mEpisodes = new QTreeWidget;
	mEpisodes->setHeaderLabels({ tr("Episode"), tr("File"), tr("Size"), tr("Sources"), QString() });
	mEpisodes->setRootIsDecorated(false);	// the Choose button opens the other files of an episode
	mEpisodes->setExpandsOnDoubleClick(false);
	mEpisodes->setSelectionMode(QAbstractItemView::ExtendedSelection);
	mEpisodes->setUniformRowHeights(true);
	mEpisodes->header()->setStretchLastSection(false);
	mEpisodes->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	mEpisodes->header()->setResizeContentsPrecision(0);
	mEpisodes->header()->setSectionResizeMode(EP_COL_FILE, QHeaderView::Stretch);
	mEpisodes->header()->moveSection(EP_COL_GET, 0);
	mEpisodes->hide();

	under->addWidget(mResults, 1);
	under->addWidget(mEpisodes, 1);
	mViews->addWidget(files);
	mNews = new SimpleNewsPage;
	mViews->addWidget(mNews);
	mViews->setCurrentWidget(mNews);
	connect(mNews, SIGNAL(postsChanged()), this, SLOT(postsFound()));
	l->addWidget(mViews, 1);

	QHBoxLayout *bottom = new QHBoxLayout;
	mInfo = makeHint(QString());
	mGet = new QPushButton(tr("Download"));
	mGet->setObjectName("primary");
	mGet->hide();	// each row has its button: this one is for several rows
	connect(mViews, &QStackedWidget::currentChanged, mGet, [this](int view)
	{
		mGet->setVisible(view == 1 && (seriesView()? mEpisodes->selectedItems() : mResults->selectedItems()).size() > 1);
		mEveryFile->setVisible(view == 0);
		mInfo->setVisible(view != 2);	// the new posts have their own line
	});
	mEveryFile = new QPushButton(tr("All the files with these words"));
	mEveryFile->hide();
	connect(mEveryFile, SIGNAL(clicked()), this, SLOT(showEveryFile()));
	mInfo->hide();
	mOthers = new QPushButton;
	mOthers->hide();
	connect(mOthers, SIGNAL(clicked()), this, SLOT(showOthers()));
	bottom->addWidget(mInfo, 1);
	bottom->addWidget(mEveryFile);
	bottom->addWidget(mOthers);
	bottom->addWidget(mGet);
	l->addLayout(bottom);

	connect(go, SIGNAL(clicked()), this, SLOT(search()));
	connect(mQuery, SIGNAL(returnPressed()), this, SLOT(search()));
	connect(mQuery, &QLineEdit::textChanged, this, [this](const QString& text) { if(text.isEmpty()) search(); });
	QTimer *states = new QTimer(this);
	connect(states, SIGNAL(timeout()), this, SLOT(showStates()));
	states->start(2000);
	connect(mGet, SIGNAL(clicked()), this, SLOT(downloadSelected()));
	connect(mResults, &QTreeWidget::itemSelectionChanged, this, [this]()
	{
		const int n = mResults->selectedItems().size();
		mGet->setText(n > 1? tr("Download %1 files").arg(n) : tr("Download"));
		mGet->setVisible(n > 1 && mViews->currentIndex() == 1);
	});
	addMenu(mResults, { mGet });
	connect(mEpisodes, &QTreeWidget::itemSelectionChanged, this, [this]()
	{
		const int n = mEpisodes->selectedItems().size();
		mGet->setText(n > 1? tr("Download %1 files").arg(n) : tr("Download"));
		mGet->setVisible(n > 1 && mViews->currentIndex() == 1);
		mSeasonChosen = mSeasonChosen || n > 0;	// the season does not change under the mouse
	});
	addMenu(mEpisodes, { mGet });
	connect(mEpisodes, SIGNAL(itemDoubleClicked(QTreeWidgetItem*,int)), this, SLOT(downloadSelected()));
	connect(mEpisodes, SIGNAL(itemExpanded(QTreeWidgetItem*)), mButtonsTimer, SLOT(start()));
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

	mOtherTitlesTimer = new QTimer(this);
	mOtherTitlesTimer->setSingleShot(true);
	connect(mOtherTitlesTimer, SIGNAL(timeout()), this, SLOT(searchOtherTitles()));
	mRetryTimer = new QTimer(this);
	mRetryTimer->setSingleShot(true);
	connect(mRetryTimer, SIGNAL(timeout()), this, SLOT(sendSearch()));

	mLookupTimer = new QTimer(this);
	mLookupTimer->setSingleShot(true);
	mLookupTimer->setInterval(700);
	connect(mLookupTimer, SIGNAL(timeout()), this, SLOT(lookUpVisiblePosters()));
	connect(mResults->verticalScrollBar(), SIGNAL(valueChanged(int)), mLookupTimer, SLOT(start()));

	mArrivedTimer = new QTimer(this);
	mArrivedTimer->setSingleShot(true);
	mArrivedTimer->setInterval(400);
	connect(mArrivedTimer, SIGNAL(timeout()), this, SLOT(showArrived()));

	connect(mButtonsTimer, SIGNAL(timeout()), this, SLOT(showButtons()));
	connect(mResults->verticalScrollBar(), SIGNAL(valueChanged(int)), mButtonsTimer, SLOT(start()));
	connect(mResults->header(), SIGNAL(sortIndicatorChanged(int,Qt::SortOrder)), mButtonsTimer, SLOT(start()));
	mResults->viewport()->installEventFilter(this);
	enlargeOnClick(mResults->viewport(), true, [this](const QPoint& pos)
	{
		const QTreeWidgetItem *it = rowOfPicture(mResults, SEARCH_COL_NAME, pos);
		return it? pictureOfFile(it->text(SEARCH_COL_NAME), RsFileHash(it->data(SEARCH_COL_NAME, ROLE_HASH).toString().toStdString())) : ShownPicture();
	});
	connect(mEpisodes->verticalScrollBar(), SIGNAL(valueChanged(int)), mButtonsTimer, SLOT(start()));
	mEpisodes->viewport()->installEventFilter(this);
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

static const int NO_FILM_MS = 25000;	// without any file of the films found: said so

void SimpleSearchPage::search()
{
	const QString query = mQuery->text().simplified();

	if(!rsFiles)
		return;

	++mSearchCount;	// drops what is still on its way for an older search
	++mFilmsCount;
	mOtherTitlesTimer->stop();
	mNamesSeen.clear();
	mUnknownSeries.clear();
	mMusic.clear();
	mAlbumsPlaced = 0;
	mEveryFile->setText(mKind == "music"? tr("All the songs, one by one") : tr("All the files with these words"));
	mRetryTimer->stop();
	mQueries.clear();
	mGrid->clear();
	mResults->clear();
	mRows.clear();
	mArrived.clear();
	mFilms.clear();
	mFilm = -1;
	mHidden.clear();
	mOthers->hide();
	mBack->hide();
	clearDetails();
	mFilmTitle->clear();

	mAllFiles = false;
	mNews->setWords(query);
	if(query.isEmpty())
	{
		mViews->setCurrentWidget(mNews);	// nothing asked: what is new
		return;
	}
	if(mKind == "software" || mKind == "games" || mKind == "other")
	{
		searchFiles(typedQueries());
		return;
	}
	if(mKind == "music")
	{
		searchAlbums(query);
		return;
	}

	// Films and series: the ones Wikipedia knows by that name, with their posters; the files of one on a click.
	mViews->setCurrentIndex(0);
	mInfo->setText(tr("Searching..."));
	mFilmsRefused = false;
	mPosterDownloads = 0;
	mPending = 0;
	mFilmsSince.start();
	mSends = 0;
	useQueries(typedQueries());	// a film shows once a friend has a file of it
	for(const bool series: { false, true })
		if(mKind == "all" || series == (mKind == "series"))
		{
			mPending += 2;
			askFilms("en", query, series);
			askFilms("fr", query, series);
		}

	const uint32_t films_id = mFilmsCount;
	QTimer::singleShot(45000, this, [this,films_id]()
	{
		if(mFilmsCount == films_id && mFilms.empty() && mPending > 0)
			filmsFailed(tr("Wikipedia does not answer: here are the files with these words."));
	});
	QTimer::singleShot(NO_FILM_MS, this, [this,films_id]()
	{
		if(mFilmsCount == films_id && mFilm < 0 && mViews->currentIndex() == 0)
			showFilms();	// says that there is nothing
	});
}

void SimpleSearchPage::searchFiles(const QStringList& queries)
{
	++mSearchCount;
	mViews->setCurrentIndex(1);
	showBack();
	mResults->clear();
	mRows.clear();
	mEpisodes->clear();
	mEpisodeFiles.clear();
	mCopies.clear();
	mCopySongs.clear();
	mBySeason.clear();
	mArrived.clear();
	mAsked.clear();
	mResults->setVisible(!seriesView());
	mEpisodes->setVisible(seriesView());
	mHidden.clear();
	mOthers->hide();
	mInfo->setText(tr("Searching... results arrive over a few minutes, as your friends answer."));

	mSends = 0;
	mQueries.clear();
	useQueries(queries);
}

// These words too: what is known of them at once, the rest when the friends answer.
void SimpleSearchPage::useQueries(const QStringList& queries)
{
	const QDateTime now = QDateTime::currentDateTimeUtc();
	bool to_send = false;
	for(const QString& q: queries)
	{
		if(q.isEmpty() || mQueries.contains(q))
			continue;
		const int n = mQueries.size();
		mQueries << q;
		auto kept = mKeptSearches.find(q);
		if(kept != mKeptSearches.end() && kept->second.when.secsTo(now) >= KEEP_SEARCH_SECONDS)
		{
			mKeptSearches.erase(kept);
			kept = mKeptSearches.end();
		}
		if(kept == mKeptSearches.end() || !kept->second.answered)
			to_send = true;
		else
			for(Found f: kept->second.files)
			{
				f.query = n;
				mArrived.push_back(f);
			}
	}
	if(!mArrived.empty())
		mArrivedTimer->start();
	if(to_send)
		sendSearch();
}

bool SimpleSearchPage::anyAnswer() const
{
	for(const QString& q: mQueries)
	{
		const auto kept = mKeptSearches.find(q);
		if(kept != mKeptSearches.end() && kept->second.answered)
			return true;
	}
	return false;
}

// A search goes once, to the friends connected at that moment: one sent while the links are being made, or
// lost with a link, would leave the page empty for ever. It is sent again, less and less often, until the first
// result. Only the results of one sending are kept: each sending finds the same files, counted as sources.
void SimpleSearchPage::sendSearch()
{
	static const std::vector<int> pauses = { 12, 20, 30, 45, 60, 90, 120 };	// seconds
	const bool again = sender() == mRetryTimer;
	if(!rsFiles || mQueries.isEmpty() || (again && anyAnswer()))
		return;

	const int sending = ++mSends;
	if(size_t(sending) <= pauses.size())
		mRetryTimer->start(1000 * pauses[sending - 1]);

	if(mKeptSearches.size() >= 60)	// the old ones go, not those of this page
		for(auto it = mKeptSearches.begin(); it != mKeptSearches.end(); )
			it = mQueries.contains(it->first)? std::next(it) : mKeptSearches.erase(it);

	// All the words, in any order and whatever is between them: file names have dots, years, languages.
	for(const QString& q: mQueries)
	{
		KeptSearch& kept = mKeptSearches[q];
		if(kept.answered || (!again && kept.sends > 0 && kept.when.secsTo(QDateTime::currentDateTimeUtc()) < 60))
			continue;
		std::list<std::string> words;
		for(const QString& w: q.split(' ', Qt::SkipEmptyParts))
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
		kept.when = QDateTime::currentDateTimeUtc();
		mRequests[id] = { q, ++kept.sends };
	}
}

void SimpleSearchPage::gotFiles(uint32_t request, const std::vector<TurtleFileInfoV2>& results)
{
	const auto r = mRequests.find(request);
	if(r == mRequests.end() || results.empty())
		return;
	const auto kept = mKeptSearches.find(r->second.query);
	if(kept == mKeptSearches.end())
		return;
	if(!kept->second.answered)
		kept->second.answered = r->second.sending;
	else if(kept->second.answered != r->second.sending)
		return;

	const int n = mQueries.indexOf(r->second.query);	// -1: of an older search, kept for the next time
	for(const TurtleFileInfoV2& f: results)
	{
		kept->second.files.push_back({ f.fHash, f.fName, f.fSize, n });
		if(n >= 0)
			mArrived.push_back(kept->second.files.back());
	}
	if(n >= 0 && !mArrivedTimer->isActive())
		mArrivedTimer->start();
}

// Answers come in many small parts, each from another friend: shown together a few times per second.
void SimpleSearchPage::showArrived()
{
	if(mFilm < 0 && mViews->currentIndex() != 1)
	{
		lookForFilms();
		return;
	}
	std::vector<Found> arrived;
	arrived.swap(mArrived);

	mResults->setSortingEnabled(false);	// sorted once for all of them, below
	for(const Found& f: arrived)
	{
		const QString name = QString::fromUtf8(f.name.c_str());
		if(albumView())
			addAlbumFile(f);
		else if(seriesView() && isFileOfFilm(name))
			addEpisodeFile(f, false);
		else if(mFilm < 0? isOfKind(name) : isFileOfFilm(name))
			addResult(f.hash, f.name, f.size, f.query);
		else if(isVideo(name))
			mHidden.push_back(f);
	}
	mResults->setSortingEnabled(true);
	mButtonsTimer->start();
	if(seriesView())
		showSeasons();
	showCount();
}

// The Download buttons of the rows on screen: a search may give thousands of rows, a widget in each would block the window.
void SimpleSearchPage::showButtons()
{
	if(seriesView())
	{
		showEpisodeButtons();
		return;
	}
	const QRect view = mResults->viewport()->rect();
	for(QTreeWidgetItem *it = mResults->itemAt(view.topLeft() + QPoint(1, 1));
	    it && mResults->visualItemRect(it).top() < view.bottom(); it = mResults->itemBelow(it))
		if(!mResults->itemWidget(it, SEARCH_COL_GET))
			setRowButtons(it, SEARCH_COL_GET, { downloadButton(it, mGet, mInfo, it->data(SEARCH_COL_NAME, ROLE_HASH).toString()) });
	showStates();
}

void SimpleSearchPage::showStates()
{
	if(!isVisible() || mViews->currentIndex() != 1)
		return;
	const std::set<RsFileHash> now = downloadsNow();
	const bool changed = now != mDownloads;
	mDownloads = now;
	if(seriesView() && changed)
		showEpisodes();	// the file of an episode is the one that was chosen
	showDownloadStates(seriesView()? mEpisodes : mResults, now);
	if(!seriesView())
		return;

	// The whole season: cancelled as easily as it was asked.
	uint64_t size = 0;
	QStringList running;
	const QStringList season = bestFilesOfSeason(&size);
	int there = 0;
	for(const QString& h: season)
	{
		FileInfo info;
		const RsFileHash hash(h.toStdString());
		if(!now.count(hash) || !rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
			continue;
		++there;
		if(info.downloadStatus != FT_STATE_COMPLETE)
			running << h;
	}
	mSeasonRunning = there == season.size()? running : QStringList();
	mGetSeason->setText(!mSeasonRunning.isEmpty()? (albumView()? tr("Cancel the album (%1 files)") : tr("Cancel the season (%1 files)")).arg(running.size())
	                    : (albumView()? tr("Download the album (%1 songs, %2)") : tr("Download the season (%1 episodes, %2)")).arg(season.size()).arg(misc::friendlyUnit(size)));
	mGetSeason->setEnabled(there < season.size() || !running.isEmpty());
}

// A search of files by words only: music, or what is neither a film nor music.
bool SimpleSearchPage::isOfKind(const QString& file) const
{
	static const QStringList audio = { "mp3", "flac", "ogg", "oga", "m4a", "m4b", "aac", "wav", "wma", "opus", "ape", "alac", "aiff", "mka" };
	if(mAllFiles)
		return true;
	const QString suffix = QFileInfo(file).suffix().toLower();
	if(mKind == "music")
		return audio.contains(suffix);
	if(mKind != "software" && mKind != "games" && mKind != "other")
		return true;

	static const QStringList programs = { "exe", "msi", "msix", "appx", "dmg", "pkg", "appimage", "apk", "xapk", "aab", "ipa", "deb", "rpm", "flatpak",
	                                      "snap", "run", "jar", "iso", "img", "bin", "cue", "nrg", "mdf", "mds" };
	static const QStringList archives = { "zip", "7z", "rar", "tar", "gz", "tgz", "bz2", "xz", "zst" };
	static const QStringList consoles = { "nes", "sfc", "smc", "gb", "gbc", "gba", "nds", "3ds", "cia", "n64", "z64", "v64", "xci", "nsp", "nsz", "wbfs",
	                                      "rvz", "gcm", "gcz", "wad", "cso", "chd", "pbp", "vpk", "gdi", "cdi", "xiso", "rom" };
	static const QRegularExpression game("\\b(games?|jeux?|repack|fitgirl|dodi|elamigos|gog|skidrow|codex|rune|tenoke|razor1911|flt|roms?|"
	                                     "ps[1-5x]|psp|xbox|nintendo|switch|wii|gamecube|dreamcast|megadrive)\\b", QRegularExpression::CaseInsensitiveOption);
	const bool of_console = consoles.contains(suffix), program = programs.contains(suffix), archive = archives.contains(suffix);
	// The name of an installer or of an archive seldom says what it holds: Games shows them too, Software leaves out
	// those that name a game, and an archive may be anything.
	if(mKind == "games")
		return of_console || program || archive;
	if(mKind == "software")
		return (program || archive) && !game.match(QString(file).replace('_', ' ')).hasMatch();
	return !of_console && !program && !audio.contains(suffix) && !isVideo(file);
}

void SimpleSearchPage::showEveryFile()
{
	++mFilmsCount;	// a late answer does not replace the files
	mPosterDownloads = 0;
	mAllFiles = mKind != "music";
	searchFiles(typedQueries());
}

// Posts of the followed channels with the words typed: they show with the films, at once.
void SimpleSearchPage::postsFound()
{
	if(mQuery->text().trimmed().isEmpty())
		return;
	if(mViews->currentIndex() == 0)
		showFilms();
	showBack();
}

void SimpleSearchPage::showBack()
{
	const bool tiles = !mFilms.empty() || !mNews->tiles().empty();
	mBack->setVisible(mViews->currentIndex() == 1 && (mFilm >= 0 || tiles));
}

bool SimpleSearchPage::eventFilter(QObject *object, QEvent *event)
{
	if((object == mResults->viewport() || object == mEpisodes->viewport()) && (event->type() == QEvent::Resize || event->type() == QEvent::Show))
		mButtonsTimer->start();
	return QWidget::eventFilter(object, event);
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
	const auto known = mRows.constFind(h);
	if(known != mRows.constEnd())
	{
		// Both titles of a film find the same files: the sources of one query, not of the two.
		QTreeWidgetItem *it = known.value();
		const int count = it->data(SEARCH_COL_NAME, ROLE_COUNT + query).toInt() + 1;
		it->setData(SEARCH_COL_NAME, ROLE_COUNT + query, count);
		if(count > it->data(SEARCH_COL_SOURCES, Qt::DisplayRole).toInt())
			it->setData(SEARCH_COL_SOURCES, Qt::DisplayRole, count);
		return;
	}

	QTreeWidgetItem *it = new QTreeWidgetItem;
	mRows.insert(h, it);
	it->setSizeHint(SEARCH_COL_GET, QSize(110, 34));	// its button comes when the row shows
	it->setText(SEARCH_COL_NAME, QString::fromUtf8(name.c_str()));
	it->setData(SEARCH_COL_NAME, ROLE_HASH, h);
	it->setData(SEARCH_COL_NAME, ROLE_SIZE, QVariant::fromValue<qulonglong>(size));
	it->setText(SEARCH_COL_SIZE, misc::friendlyUnit(size));
	it->setData(SEARCH_COL_SOURCES, Qt::DisplayRole, 1);
	it->setData(SEARCH_COL_NAME, ROLE_COUNT + query, 1);
	it->setToolTip(SEARCH_COL_NAME, it->text(SEARCH_COL_NAME));
	if(mFilm >= 0)
	{
		mResults->addTopLevelItem(it);
		// its poster is beside the list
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
	if(seriesView())
	{
		QStringList hashes;
		for(const QTreeWidgetItem *it: mEpisodes->selectedItems())
			hashes << it->data(EP_COL_NAME, ROLE_HASH).toString().split(',');
		requestEpisodes(hashes);
		return;
	}
	const QList<QTreeWidgetItem*> rows = mResults->selectedItems();
	if(rows.size() < 2)
	{
		download(rows.isEmpty()? nullptr : rows.first());
		return;
	}
	int added = 0;
	for(QTreeWidgetItem *it: rows)
		added += request(it);
	mInfo->setText(added == rows.size()? tr("%1 files added to your downloads.").arg(added)
	                                   : tr("%1 files added to your downloads, you already had the %2 others.").arg(added).arg(rows.size() - added));
}

void SimpleSearchPage::download(QTreeWidgetItem *item)
{
	if(!item || !rsFiles)
		return;
	mInfo->setText((request(item)? tr("\"%1\" is in your downloads.")
	                             : tr("You already have \"%1\", or it is already downloading.")).arg(item->text(SEARCH_COL_NAME)));
}

bool SimpleSearchPage::request(QTreeWidgetItem *item)
{
	return request(item->text(SEARCH_COL_NAME), RsFileHash(item->data(SEARCH_COL_NAME, ROLE_HASH).toString().toStdString()),
	               item->data(SEARCH_COL_NAME, ROLE_SIZE).toULongLong());
}

bool SimpleSearchPage::request(const QString& name, const RsFileHash& hash, uint64_t size)
{
	std::string dest;
	QString as = name;
	if(albumView())
	{
		// The songs of an album together in its folder, in their order.
		const SimpleMusic::Album& a = mFilms[mFilm].music;
		dest = rsFiles->getDownloadDirectory() + "/" + safeName(((a.artist.isEmpty()? QString() : a.artist + " - ") + withoutBrackets(a.title)).toUtf8().constData());
		const EpisodeFile f = mEpisodeFiles.value(QString::fromStdString(hash.toStdString()));
		if(f.season == 1 && f.episode > 0 && f.episode <= a.tracks.size())
			as = QString::fromUtf8(safeName(QString("%1 - %2.%3").arg(f.episode, 2, 10, QChar('0')).arg(a.tracks[f.episode - 1], QFileInfo(name).suffix()).toUtf8().constData()).c_str());
	}
	if(albumView())
	{
		// Another copy of this album is there or on its way: not under the same names.
		const std::string folder = dest;
		std::set<std::string> taken;
		for(const RsFileHash& h: downloadsNow())
		{
			FileInfo info;
			if(h != hash && rsFiles->FileDetails(h, RS_FILE_HINTS_DOWNLOAD, info) && info.downloadStatus != FT_STATE_COMPLETE)
				taken.insert(info.path + "/" + info.fname);
		}
		for(int n = 2; n < 20 && (taken.count(dest + "/" + as.toUtf8().constData()) || QFileInfo::exists(QString::fromUtf8(dest.c_str()) + "/" + as)); ++n)
			dest = folder + " (" + std::to_string(n) + ")";
	}
	if(!requestStreaming(as.toUtf8().constData(), hash, size, dest))
		return false;

	const bool right_film = mFilm >= 0 && (albumView() || isFileOfFilm(name));
	const QByteArray of_film = right_film? mFilms[mFilm].data : QByteArray();
	keepDownloadPoster(hash, of_film.isEmpty()? knownPosterFor(name, hash) : of_film, name);
	if(albumView() && !of_film.isEmpty())	// for its folder in My media
	{
		QFile cover(webPosterFile("album " + QFileInfo(QString::fromUtf8(dest.c_str())).fileName()));
		if(!cover.exists() && cover.open(QIODevice::WriteOnly))
			cover.write(of_film);
	}
	return true;
}

/******************************************************************************/
/*                                 Downloads                                  */
/******************************************************************************/

static const int ROLE_ARCHIVE = Qt::UserRole + 1;	// in DL_COL_STATE: the path of a finished archive
enum { DL_COL_NAME = 0, DL_COL_PROGRESS = 1, DL_COL_SOURCES = 2, DL_COL_STATE = 3, DL_COL_DO = 4 };

static QString stateInWords(const FileInfo& info)
{
	switch(info.downloadStatus)
	{
	case FT_STATE_DOWNLOADING:   return QObject::tr("%1/s").arg(misc::friendlyUnit(uint64_t(info.tfRate * 1024.0)));
	case FT_STATE_WAITING:       return QObject::tr("Waiting for a source");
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
	mList->setHeaderLabels({ tr("Name"), tr("Progress"), tr("Sources"), tr("State"), QString() });
	mList->setRootIsDecorated(false);
	mList->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	mList->header()->setSectionResizeMode(DL_COL_NAME, QHeaderView::Stretch);
	mList->header()->setStretchLastSection(false);
	mList->header()->moveSection(DL_COL_DO, 0);	// beside the name
	mList->setIconSize(DOWNLOAD_POSTER_SIZE);
	mList->setSelectionMode(QAbstractItemView::ExtendedSelection);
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

	addMenu(mList, { mPlay, mPause, mCancel, mOpen });
	connect(mPause, SIGNAL(clicked()), this, SLOT(pauseOrResume()));
	connect(mCancel, SIGNAL(clicked()), this, SLOT(cancel()));
	connect(mOpen, SIGNAL(clicked()), this, SLOT(openFolder()));
	connect(mPlay, SIGNAL(clicked()), this, SLOT(play()));
	connect(mList, SIGNAL(itemDoubleClicked(QTreeWidgetItem*,int)), this, SLOT(play()));
	enlargeOnClick(mList->viewport(), true, [this](const QPoint& pos)
	{
		const QTreeWidgetItem *it = rowOfPicture(mList, DL_COL_NAME, pos);
		return it? pictureOfFile(it->text(DL_COL_NAME), hashOf(it)) : ShownPicture();
	});
	connect(mList, SIGNAL(itemSelectionChanged()), this, SLOT(updateButtons()));
	connect(SimpleArchives::instance(), SIGNAL(changed()), this, SLOT(refresh()));

	mTimer = new QTimer(this);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(refresh()));
	mTimer->start(2000);
	refresh();
}

RsFileHash SimpleDownloadsPage::hashOf(const QTreeWidgetItem *row)
{
	return RsFileHash(row->data(DL_COL_NAME, ROLE_HASH).toString().toStdString());
}

// The selected files that are not complete.
QList<QTreeWidgetItem*> SimpleDownloadsPage::selectedUnfinished() const
{
	QList<QTreeWidgetItem*> rows;
	for(QTreeWidgetItem *it: mList->selectedItems())
		if(it->data(DL_COL_STATE, Qt::UserRole).toUInt() != FT_STATE_COMPLETE)
			rows << it;
	return rows;
}

static bool allPaused(const QList<QTreeWidgetItem*>& rows)
{
	for(const QTreeWidgetItem *it: rows)
		if(it->data(DL_COL_STATE, Qt::UserRole).toUInt() != FT_STATE_PAUSED)
			return false;
	return !rows.isEmpty();
}

void SimpleDownloadsPage::updateButtons()
{
	const QList<QTreeWidgetItem*> rows = selectedUnfinished();
	mPause->setEnabled(!rows.isEmpty());
	mPause->setText(allPaused(rows)? tr("Resume") : tr("Pause"));
	mCancel->setEnabled(!rows.isEmpty());
	const QTreeWidgetItem *one = mList->selectedItems().size() == 1? mList->selectedItems().first() : nullptr;
	const QString archive = one? one->data(DL_COL_STATE, ROLE_ARCHIVE).toString() : QString();
	const SimpleArchives::State unpacked = archive.isEmpty()? SimpleArchives::PACKED : SimpleArchives::instance()->stateOf(archive);
	mPlay->setEnabled(one && unpacked != SimpleArchives::WAITING && unpacked != SimpleArchives::UNPACKING);
	mPlay->setText(archive.isEmpty()? tr("Play") : unpacked == SimpleArchives::UNPACKED? tr("Open") : tr("Extract"));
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

	// In the order of the names in each folder: the songs of an album, the episodes of a season.
	std::vector<std::pair<RsFileHash,FileInfo>> files;
	for(const RsFileHash& hash: hashes)
	{
		FileInfo info;
		if(rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
			files.push_back({ hash, info });
	}
	std::sort(files.begin(), files.end(), [](const std::pair<RsFileHash,FileInfo>& a, const std::pair<RsFileHash,FileInfo>& b)
	{
		return std::tie(a.second.path, a.second.fname) < std::tie(b.second.path, b.second.fname);
	});

	for(const auto& file: files)
	{
		const FileInfo& info = file.second;
		const QString h = QString::fromStdString(file.first.toStdString());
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

		// Sources: the friends and the tunnels that have the file and are online. A finished file needs none.
		const bool done = info.downloadStatus == FT_STATE_COMPLETE;
		const auto online = std::count_if(info.peers.begin(), info.peers.end(), [](const TransferInfo& t) { return t.status != FT_STATE_WAITING; });
		const auto sending = std::count_if(info.peers.begin(), info.peers.end(), [](const TransferInfo& t) { return t.tfRate > 0; });
		it->setText(DL_COL_SOURCES, done? QString() : QString::number(online));
		it->setToolTip(DL_COL_SOURCES, done? QString() : tr("%1 have the file, %2 sending it now").arg(online).arg(sending));
		it->setTextAlignment(DL_COL_SOURCES, Qt::AlignCenter);
		it->setToolTip(DL_COL_NAME, it->text(DL_COL_NAME));
		it->setToolTip(DL_COL_STATE, info.downloadStatus == FT_STATE_WAITING? tr("RetroShare keeps trying") : QString());
		it->setData(DL_COL_STATE, Qt::UserRole, info.downloadStatus);
		const QString path = QString::fromUtf8(info.path.c_str());
		const bool archive = done && SimpleArchives::available() && SimpleUnpack::isArchive(path) && QFileInfo::exists(path);
		const SimpleArchives::State unpacked = archive? SimpleArchives::instance()->stateOf(path) : SimpleArchives::PACKED;
		it->setData(DL_COL_STATE, ROLE_ARCHIVE, archive? path : QString());
		if(archive && unpacked != SimpleArchives::PACKED)
			it->setText(DL_COL_STATE, SimpleArchives::instance()->inWords(path));

		// The buttons of the row, made again only when they change.
		const bool playable = info.downloadStatus == FT_STATE_COMPLETE || info.transfered > 0;
		const int buttons = archive? 100 + unpacked : (info.downloadStatus == FT_STATE_COMPLETE? 1 : info.downloadStatus == FT_STATE_PAUSED? 2 : 3) + (playable? 10 : 0);
		if(it->data(DL_COL_DO, Qt::UserRole).toInt() != buttons)
		{
			it->setData(DL_COL_DO, Qt::UserRole, buttons);
			QList<QPushButton*> row;
			if(archive)
			{
				if(unpacked == SimpleArchives::UNPACKED)
					row << rowButton(it, mPlay, tr("Open"));
				else if(unpacked == SimpleArchives::PACKED || unpacked == SimpleArchives::FAILED)
					row << rowButton(it, mPlay, tr("Extract"));
			}
			else if(playable)
				row << rowButton(it, mPlay, tr("Play"));
			if(info.downloadStatus != FT_STATE_COMPLETE)
				row << rowButton(it, mPause, info.downloadStatus == FT_STATE_PAUSED? tr("Resume") : tr("Pause")) << rowButton(it, mCancel, tr("Cancel"));
			setRowButtons(it, DL_COL_DO, row);
		}
	}
	for(auto& r: rows)
		delete r.second;
	lookUpPosters();

	updateButtons();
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
	const QList<QTreeWidgetItem*> rows = selectedUnfinished();
	if(rows.isEmpty() || !rsFiles)
		return;

	const uint32_t action = allPaused(rows)? RS_FILE_CTRL_START : RS_FILE_CTRL_PAUSE;
	for(const QTreeWidgetItem *it: rows)
		rsFiles->FileControl(hashOf(it), action);
	refresh();
}

void SimpleDownloadsPage::cancel()
{
	const QList<QTreeWidgetItem*> rows = selectedUnfinished();
	if(rows.isEmpty() || !rsFiles)
		return;

	// The rows may change while the question is shown.
	std::vector<RsFileHash> hashes;
	for(const QTreeWidgetItem *it: rows)
		hashes.push_back(hashOf(it));

	const QString question = rows.size() == 1? tr("Cancel \"%1\"? What was received is deleted.").arg(rows.first()->text(DL_COL_NAME))
	                                         : tr("Cancel these %1 downloads? What was received is deleted.").arg(rows.size());
	if(QMessageBox::question(this, tr("Cancel the download"), question) != QMessageBox::Yes)
		return;

	for(const RsFileHash& hash: hashes)
	{
		FileInfo info;
		if(rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info) && info.downloadStatus == FT_STATE_COMPLETE)
			continue;	// it ended meanwhile: kept
		rsFiles->FileCancel(hash);
		QFile::remove(downloadPosterFile(hash));
	}
	refresh();
}

SimpleDownloadsPage::~SimpleDownloadsPage()
{
	for(const QString& link: mPlayLinks)
		QFile::remove(link);
}

// A player takes seconds to show: until it takes the focus, or 20 s at most, another click must not open a second
// one, and a notice in the middle of the window says that it is on its way.
static const int PLAYER_START_MS = 20000;
static const int PLAYER_FASTEST_MS = 1500;	// the focus lost sooner is not the player's doing
static bool sPlayerStarts = false;

static void waitForPlayer(const QString& path)
{
	QWidget *window = QApplication::activeWindow();
	for(QWidget *w: QApplication::topLevelWidgets())
		if(!window && w->isVisible() && qobject_cast<QMainWindow*>(w))
			window = w;

	sPlayerStarts = true;
	QObject *wait = new QObject(qApp);
	QObject::connect(wait, &QObject::destroyed, qApp, []() { sPlayerStarts = false; });
	QTimer::singleShot(PLAYER_START_MS, wait, &QObject::deleteLater);
	QTimer::singleShot(PLAYER_FASTEST_MS, wait, [wait]()
	{
		if(QGuiApplication::applicationState() != Qt::ApplicationActive)
			wait->deleteLater();
		QObject::connect(qApp, &QGuiApplication::applicationStateChanged, wait, [wait](Qt::ApplicationState state)
		{
			if(state != Qt::ApplicationActive)
				wait->deleteLater();
		});
	});

	if(!window)
		return;
	QLabel *notice = new QLabel(QObject::tr("Opening the player...") + "\n"
	                            + QFontMetrics(window->font()).elidedText(QFileInfo(path).fileName(), Qt::ElideMiddle, 380), window);
	notice->setTextFormat(Qt::PlainText);
	notice->setAlignment(Qt::AlignCenter);
	notice->setStyleSheet("background: #FF9F43; color: #17120A; border-radius: 10px; padding: 18px 28px; font-weight: bold;");
	notice->adjustSize();
	notice->move((window->width() - notice->width()) / 2, (window->height() - notice->height()) / 2);
	notice->show();
	QObject::connect(wait, &QObject::destroyed, notice, &QObject::deleteLater);
}

// shown: the name to give, when the path is a list of files.
static bool startPlayer(const QString& path, const QString& shown)
{
	if(sPlayerStarts)
		return true;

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

	const bool started = player.isEmpty()? QDesktopServices::openUrl(QUrl::fromLocalFile(path))
	                                     : QProcess::startDetached(player, { path });
	if(started)
		waitForPlayer(shown.isEmpty()? path : shown);
	return started;
}

// One after the other.
static bool startPlayer(const QStringList& paths)
{
	if(paths.size() < 2)
		return !paths.isEmpty() && startPlayer(paths.first());
	QFile list(QString::fromUtf8(RsAccounts::AccountDirectory().c_str()) + "/simple-album.m3u8");
	if(!list.open(QIODevice::WriteOnly))
		return startPlayer(paths.first());
	for(const QString& p: paths)
		list.write(QDir::toNativeSeparators(p).toUtf8() + "\n");
	list.close();
	return startPlayer(list.fileName(), paths.first());
}

// The music or the videos of an archive in the player, anything else in the file manager.
static void openUnpacked(const QString& archive)
{
	const QString folder = SimpleUnpack::folderOf(archive);
	QStringList media;
	QDirIterator it(folder, QDir::Files, QDirIterator::Subdirectories);
	while(it.hasNext() && media.size() < 1000)
	{
		const QString file = it.next();
		if(SimpleMusic::isAudio(file) || isVideo(file))
			media << file;
	}
	std::sort(media.begin(), media.end(), [](const QString& a, const QString& b) { return a.compare(b, Qt::CaseInsensitive) < 0; });
	if(!startPlayer(media))
		QDesktopServices::openUrl(QUrl::fromLocalFile(folder));
}

void SimpleDownloadsPage::play()
{
	const QList<QTreeWidgetItem*> rows = mList->selectedItems();
	if(rows.size() != 1)
		return;
	const QString archive = rows.first()->data(DL_COL_STATE, ROLE_ARCHIVE).toString();
	if(!archive.isEmpty())
	{
		if(SimpleArchives::instance()->stateOf(archive) == SimpleArchives::UNPACKED)
			openUnpacked(archive);
		else
			SimpleArchives::instance()->unpack(archive);
		refresh();
		return;
	}
	const RsFileHash hash = hashOf(rows.first());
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

enum { FR_COL_REMOVE = 0, FR_COL_NAME = 1, FR_COL_STATE = 2 };

SimpleFriendsPage::SimpleFriendsPage(QWidget *parent): QWidget(parent)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->setContentsMargins(0, 0, 0, 0);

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

	// The trial also runs on nodes that do not go through Tor: their friends do see their address.
	l->addWidget(makeHint(SimpleUi::trial()?
	                      tr("A friend sent you an invite? Paste it here. You connect once each of you has added the other.") :
	                      tr("A friend sent you an invite? Paste it here. You connect once each of you has added the other. "
	                         "A friend who does not use Tor must be reachable from the Internet; "
	                         "they do not see your address.")));
	QHBoxLayout *add = new QHBoxLayout;
	mFriendInvite = new QLineEdit;
	mFriendInvite->setPlaceholderText(tr("Paste the invite of your friend"));
	QPushButton *addButton = new QPushButton(tr("Add"));
	add->addWidget(mFriendInvite, 1);
	add->addWidget(addButton);
	l->addLayout(add);

	mFriendServerState = makeHint(QString());
	l->addWidget(mFriendServerState);

	mFriends = new QTreeWidget;
	mFriends->setRootIsDecorated(false);
	mFriends->setUniformRowHeights(true);
	mFriends->setSelectionMode(QAbstractItemView::NoSelection);
	mFriends->setHeaderLabels({ QString(), tr("Friend"), tr("State") });
	mFriends->header()->setStretchLastSection(false);
	mFriends->header()->setSectionResizeMode(FR_COL_REMOVE, QHeaderView::ResizeToContents);
	mFriends->header()->setSectionResizeMode(FR_COL_NAME, QHeaderView::Stretch);
	mFriends->header()->setSectionResizeMode(FR_COL_STATE, QHeaderView::ResizeToContents);
	mFriends->header()->setResizeContentsPrecision(0);	// measure the rows on screen only
	setButtonsOnScreen(mFriends, FR_COL_REMOVE, [this](QTreeWidgetItem *it)
	{
		const QString id = it->data(FR_COL_NAME, Qt::UserRole).toString(), name = it->text(FR_COL_NAME);
		QPushButton *remove = new QPushButton(tr("Remove"));
		remove->setObjectName("row");
		remove->setFocusPolicy(Qt::NoFocus);
		connect(remove, &QPushButton::clicked, this, [this,id,name]() { removeFriend(id, name); });
		return QList<QPushButton*>{ remove };
	});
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

	struct Row { QString id, name; bool on; };
	std::vector<Row> rows;
	int online = 0;

	for(const RsPeerId& id: ids)
	{
		RsPeerDetails det;
		if(!rsPeers->getPeerDetails(id, det))
			continue;
		const bool on = rsPeers->isOnline(id);
		online += on? 1 : 0;
		const QString name = QString::fromUtf8(det.name.c_str());
		rows.push_back({ QString::fromStdString(id.toStdString()), name.isEmpty()? tr("Friend not met yet") : name, on });
	}
	std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b)
	{ return a.on != b.on? a.on : a.name.compare(b.name, Qt::CaseInsensitive) < 0; });

	QStringList shown;
	for(const Row& f: rows)
		shown << f.id + f.name + (f.on? '1' : '0');
	if(shown != mShown)
	{
		mShown = shown;
		const int scrolled = mFriends->verticalScrollBar()->value();
		mFriends->clear();
		QList<QTreeWidgetItem*> items;	// added in one go: one by one, each lays the whole list out again
		for(const Row& f: rows)
		{
			QTreeWidgetItem *it = new QTreeWidgetItem;
			it->setData(FR_COL_NAME, Qt::UserRole, f.id);
			it->setSizeHint(FR_COL_REMOVE, QSize(110, 34));
			it->setText(FR_COL_NAME, f.name);
			it->setText(FR_COL_STATE, f.on? tr("Connected") : tr("Not connected"));
			items << it;
		}
		mFriends->addTopLevelItems(items);
		mFriends->doItemsLayout();
		mFriends->verticalScrollBar()->setValue(scrolled);
	}

	QString fs;
	if(rsFriendServer)
		fs = rsFriendServer->isEnabled()? tr("RetroShare finds friends for you through Tor (friend server on). ")
		                                : tr("Automatic friends are off. ");
	mFriendServerState->setText(fs + tr("%1 friends, %2 connected.").arg(ids.size()).arg(online));
}

// The friend server does not hand this friend again: the node remembers the ones it was given.
void SimpleFriendsPage::removeFriend(const QString& id, const QString& name)
{
	const RsPeerId peer(id.toStdString());
	RsPeerDetails det;
	if(!rsPeers || !rsPeers->getPeerDetails(peer, det)
	   || QMessageBox::question(this, tr("Remove a friend"), tr("Remove \"%1\" from your friends? You will no longer be connected.").arg(name)) != QMessageBox::Yes)
		return;
	if(!det.gpg_id.isNull())
		rsPeers->removeFriend(det.gpg_id);	// with all their devices
	rsPeers->removeFriendLocation(peer);
	refresh();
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
QString SimpleChannelsPage::guessCategory(const QString& name)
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
	return CATEGORY_KEYS.contains(chosen)? chosen : SimpleChannelsPage::guessCategory(name);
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
	        "\\bS\\d{1,2}([ ._-]*E\\d{1,3})?\\b|\\b\\d{1,2}x\\d{2}\\b|saison|season|[ée]pisode|int[ée]grale|"
	        "complete series|mini-?s[ée]rie|\\bs[ée]ries?\\b|en production|tv series"),
	        QRegularExpression::CaseInsensitiveOption | QRegularExpression::UseUnicodePropertiesOption);
	static const QRegularExpression series_text(QString::fromUtf8(
	        "\\bsaison\\s*\\d|\\bseason\\s*\\d|\\bS\\d{1,2}[ ._-]*E\\d{1,3}\\b|\\b\\d{1,2}x\\d{2}\\b|\\d+\\s*[ée]pisodes"),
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
static const int NEWS_MAX_OF_CHANNEL = 30;	// with every kind shown: a channel that posts a lot does not hide the others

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
	l->setContentsMargins(0, 0, 0, 0);
	mInfo = makeHint(tr("Loading what is new..."));

	mGrid = new QListWidget;
	mGrid->setViewMode(QListView::IconMode);
	mGrid->setIconSize(POSTER_SIZE);
	mGrid->setGridSize(QSize(POSTER_SIZE.width()+20, POSTER_SIZE.height()+56));
	mGrid->setResizeMode(QListView::Adjust);
	mGrid->setMovement(QListView::Static);
	mGrid->setWordWrap(true);
	mGrid->setUniformItemSizes(true);
	l->addWidget(makeTitle(tr("New in your channels")));
	l->addWidget(mGrid, 1);
	l->addWidget(mInfo);

	connect(mGrid, SIGNAL(itemClicked(QListWidgetItem*)), this, SLOT(open(QListWidgetItem*)));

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
	const QStringList words = plainWords(mWords);
	if(!rsGxsChannels || (!isVisible() && words.isEmpty()))
		return;
	if(mLoading)
	{
		mAgain = true;
		return;
	}

	mLoading = true;
	QPointer<SimpleNewsPage> self(this);
	const QString kind = mFilter;

	// The categories the user chose: settings are read on the GUI thread only.
	std::map<QString,QString> chosen;
	Settings->beginGroup("SimpleUi");
	Settings->beginGroup("ChannelCategory");
	for(const QString& id: Settings->childKeys())
		chosen[id] = Settings->value(id).toString();
	Settings->endGroup();
	Settings->endGroup();

	// Blocking channel calls: not on the GUI thread.
	RsThread::async([self,words,kind,chosen]()
	{
		std::vector<Post> posts;
		std::list<RsGroupMetaData> channels;
		rsGxsChannels->getChannelsSummaries(channels);

		struct Ref { qint64 ts; RsGxsGroupId channel; RsGxsMessageId msg; };
		std::vector<Ref> refs, others;	// others: of the channels of series, when films are shown
		std::map<RsGxsGroupId,std::string> names;

		for(const RsGroupMetaData& g: channels)
		{
			if(!IS_GROUP_SUBSCRIBED(g.mSubscribeFlags))
				continue;

			// Channels followed before, or from the classic interface, may still ask for one month only.
			if(!SimpleUi::trial() && rsGxsChannels->getSyncPeriod(g.mGroupId) < SIMPLE_SYNC_PERIOD)
				rsGxsChannels->setSyncPeriod(g.mGroupId, SIMPLE_SYNC_PERIOD);

			// Only the posts that may be of the kind shown: the latest ones of all the channels may hold none.
			const QString channel_name = QString::fromUtf8(g.mGroupName.c_str());
			const auto choice = chosen.find(QString::fromStdString(g.mGroupId.toStdString()));
			const QString category = choice != chosen.end() && CATEGORY_KEYS.contains(choice->second)?
			            choice->second : SimpleChannelsPage::guessCategory(channel_name);
			const bool films_or_series = category == "films" || category == "series";
			if(kind == "films" || kind == "series"? !films_or_series :
			   kind != "all" && category != kind)
				continue;

			names[g.mGroupId] = g.mGroupName;
			std::vector<RsMsgMetaData> summaries;

			if(!rsGxsChannels->getContentSummaries(g.mGroupId, summaries))
				continue;

			std::vector<Ref> of_channel;
			for(const RsMsgMetaData& m: summaries)
			{
				const QString title = QString::fromUtf8(m.mMsgName.c_str());
				if(!m.mParentId.isNull()	// a comment
				   || (!words.isEmpty() && !hasWords(title, words)))
					continue;
				// The title is enough for most series; the text, read later, tells the others.
				const bool series_title = films_or_series && postCategory(title, QString(), category) == "series";
				if((kind == "films" && series_title) || (kind == "series" && !series_title && category != "series"))
					continue;
				of_channel.push_back({ qint64(m.mPublishTs), g.mGroupId, m.mMsgId });
			}
			if(kind == "all" && words.isEmpty() && of_channel.size() > size_t(NEWS_MAX_OF_CHANNEL))
			{
				std::sort(of_channel.begin(), of_channel.end(), [](const Ref& a, const Ref& b) { return a.ts > b.ts; });
				of_channel.resize(NEWS_MAX_OF_CHANNEL);
			}
			std::vector<Ref>& to = kind == "films" && category == "series"? others : refs;
			to.insert(to.end(), of_channel.begin(), of_channel.end());
		}

		// Most posts of a channel of series prove to be series once read: they take no place of a film.
		for(std::vector<Ref> *l: { &refs, &others })
		{
			std::sort(l->begin(), l->end(), [](const Ref& a, const Ref& b) { return a.ts > b.ts; });
			if(l->size() > size_t(NEWS_MAX_POSTS))
				l->resize(NEWS_MAX_POSTS);
		}
		refs.insert(refs.end(), others.begin(), others.end());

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

		RsQThreadUtils::postToObject([self,posts,words,kind]()
		{
			if(!self)
				return;
			self->mLoading = false;
			if(words != plainWords(self->mWords) || kind != self->mFilter)
			{
				self->mAgain = false;
				self->refresh();	// other words were typed, or another kind chosen, meanwhile
				return;
			}
			if(self->mAgain)
			{
				self->mAgain = false;
				self->mSoon->start();
			}
			self->showPosts(posts);
		}, qApp);
	});
}

void SimpleNewsPage::setKind(const QString& kind)
{
	if(kind == mFilter)
		return;
	mFilter = kind;
	fillGrid();	// the ones already here
	if(mGrid->count() == 0)
		mInfo->setText(tr("Loading what is new..."));
	refresh();
}

void SimpleNewsPage::setWords(const QString& words)
{
	if(words == mWords)
		return;
	mWords = words;
	mPosts.clear();	// the ones of the former words
	fillGrid();
	mInfo->setText(tr("Loading what is new..."));
	refresh();
}

bool SimpleNewsPage::isShown(const Post& p) const
{
	return mFilter == "all" || p.category == mFilter;
}

std::vector<SimpleNewsPage::Tile> SimpleNewsPage::tiles() const
{
	std::vector<Tile> l;
	if(!mWords.isEmpty())
		for(size_t i = 0; i < mPosts.size(); ++i)
			if(isShown(mPosts[i]))
				l.push_back({ int(i), mPosts[i].title, posterOf(mPosts[i]) });
	return l;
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
	emit postsChanged();
}

// The name of a series in a post title: what comes before its year, season, quality or language.
static QString seriesName(const QString& title)
{
	static const QRegularExpression cut(QString::fromUtf8(
	        "\\s*(\\(|\\[|\\b(19|20)\\d{2}\\b|\\bS\\d{1,2}([ ._-]*E\\d{1,3})?\\b|\\bsaisons?\\b|\\bseasons?\\b|"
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
	static const QRegularExpression rx(QString::fromUtf8("\\bS(\\d{1,2})([ ._-]*E\\d{1,3})?\\b|\\bsaison\\s*(\\d{1,2})|\\bseason\\s*(\\d{1,2})"),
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

// The seasons of the episodes a post gives, one file name a line (Show.S02E05.mkv, Show S02.E05, Show 2x05...).
static std::set<int> seasonsOfFiles(const QString& names)
{
	std::set<int> seasons;
	int season = 0, episode = 0;
	for(const QString& name: names.split('\n'))
		if(episodeOf(name, season, episode))
			seasons.insert(season);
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
		if(!isShown(mPosts[i]))
			continue;

		QListWidgetItem *it = new QListWidgetItem(QIcon(posterOf(mPosts[i])), mPosts[i].title);
		it->setData(Qt::UserRole, int(i));
		it->setToolTip(mPosts[i].title);
		mGrid->addItem(it);
	}

	mInfo->setText(mGrid->count()? tr("Click a poster to see its files, or type a name to search everywhere.") :
	               mFilter != "all"? tr("Nothing new of this kind. Type a name to search everywhere.") :
	               mPosts.empty() && SimpleUi::trial()? tr("No post yet in the channels you follow. Follow some in Settings, Channels, or type a name to search everywhere.") :
	               mPosts.empty()? tr("Nothing new yet: it comes by itself in a few minutes. Type a name to search everywhere.") :
	                               tr("Nothing new of this kind. Type a name to search everywhere."));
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
// Season and episode in a file name: Show.S01E03.mkv, Show 1x03.avi.
static bool episodeOf(const QString& file, int& season, int& episode)
{
	static const QRegularExpression rx("(?<![A-Za-z0-9])(?:S(\\d{1,2})[ ._-]*E(\\d{1,3})|(\\d{1,2})x(\\d{2,3}))(?!\\d)", QRegularExpression::CaseInsensitiveOption);
	const QRegularExpressionMatch m = rx.match(file);
	if(!m.hasMatch())
		return false;
	const int first = m.captured(1).isEmpty()? 3 : 1;
	season = m.captured(first).toInt();
	episode = m.captured(first + 1).toInt();
	return true;
}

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
	static const QRegularExpression episode("\\bS\\d{1,2}[ ._-]*E\\d{1,3}\\b|\\bsaison\\b|\\bseason\\b", QRegularExpression::CaseInsensitiveOption);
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
static QStringList titleKeys(const QString& title)
{
	static const QRegularExpression article("^(the|a|an|le|la|les|un|une)\\s+|^l'", QRegularExpression::CaseInsensitiveOption);
	static const QRegularExpression inner("(?<=\\s)\\d\\s+(?=\\D)");
	static const QRegularExpression brackets("\\([^)]*\\)");
	QString bare = title;
	bare.remove(brackets);
	bare = bare.trimmed();
	bare.remove(article);
	QString plain = bare;
	plain.remove(inner);
	return QStringList{ seriesKey(bare), seriesKey(plain) };
}

static bool sameKeys(const QStringList& name, const QStringList& title)
{
	for(const QString& a: name)
		for(const QString& b: title)
			if(a.length() >= 2 && b.length() >= 2 && (a.startsWith(b) || b.startsWith(a))
			   && 10 * qMin(a.length(), b.length()) >= 8 * qMax(a.length(), b.length()))
				return true;
	return false;
}

static bool sameTitle(const QString& name, const QString& title)
{
	return sameKeys(titleKeys(name), titleKeys(title));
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
	// The trial asks nothing of the web: only the interface differs from the classic one.
	if(SimpleUi::trial())
		return nullptr;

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

// TMDB gives two keys: the short one goes in the address, the long one (the "read access token") in a header.
static bool isTmdbToken(const QString& key)
{
	return key.length() > 60;
}

static QUrl tmdbUrl(const QString& path, const std::vector<std::pair<QString,QString>>& items = {}, const QString& key = tmdbKey())
{
	QUrl url("https://api.themoviedb.org/3/" + path);
	QUrlQuery q;
	if(!isTmdbToken(key))
		q.addQueryItem("api_key", key);
	for(const auto& i: items)
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);
	return url;
}

static QNetworkRequest webRequest(const QUrl& url, const QString& tmdb_key = tmdbKey())
{
	QNetworkRequest r(url);
	r.setHeader(QNetworkRequest::UserAgentHeader, "RetroShare-SimpleInterface/1.0 (poster lookup)");
	r.setTransferTimeout(60000);
	if(url.host() == "api.themoviedb.org" && isTmdbToken(tmdb_key))
		r.setRawHeader("Authorization", "Bearer " + tmdb_key.toLatin1());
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
			         << refused.toStdString()	// the error text may hold the address, with the TMDB key in it
			         << (url.host() == "api.themoviedb.org"? std::string() : " " + reply->errorString().toStdString()) << "), another Tor exit";
			if(circuit == sWebCircuit)	// the first refused request changes the exit for all
				++sWebCircuit;
			QTimer::singleShot(500, context, [url,context,done,tries]() { torGet(url, context, done, tries - 1); });
		}
	});
}

// The same page, kept in the profile for a month under a name without any key in it.
static void torGetKept(const QUrl& url, const QString& name, QObject *context, std::function<void(const QByteArray&)> done, int tries = 5)
{
	const QString dir = QString::fromUtf8(RsAccounts::AccountDirectory().c_str()) + "/simple-infos";
	QDir().mkpath(dir);
	const QString file = dir + "/" + QString::fromLatin1(QCryptographicHash::hash(name.toUtf8(), QCryptographicHash::Sha1).toHex());
	QFile f(file);
	if(QFileInfo(file).lastModified() > QDateTime::currentDateTime().addDays(-30) && f.open(QIODevice::ReadOnly))
	{
		const QByteArray data = f.readAll();
		if(!data.isEmpty())
		{
			done(data);
			return;
		}
	}
	torGet(url, context, [file,done](const QByteArray& data)
	{
		QFile f(file);
		if(!data.isEmpty() && f.open(QIODevice::WriteOnly))
			f.write(data);
		done(data);
	}, tries);
}

// The language of the summaries: the one chosen in the settings, else French if RetroShare or the computer is.
static QString infoLanguage()
{
	const QString set = Settings->valueFromGroup("SimpleUi", "InfoLanguage", QString()).toString();
	if(!set.isEmpty())
		return set;
	return Settings->getLanguageCode() == "fr" || QLocale::system().language() == QLocale::French? "fr" : "en";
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
		torGet(QUrl(image), context, [name,image,done](const QByteArray& data)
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
			rememberSource(data, image);
			refusedNames().erase(name);
			RsInfo() << "Poster lookup: found for \"" << name.toStdString() << "\"";
			done(p.scaled(SEARCH_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation));
		});
	});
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
	const QUrl url = tmdbUrl(tv? "search/tv" : "search/movie", { { "query", name }, { "language", "fr-FR" }, { "include_adult", "true" } });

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
		const QString address = "https://image.tmdb.org/t/p/w185" + poster;
		torGet(QUrl(address), context, [name,address,done](const QByteArray& data)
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
			rememberSource(data, address);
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
/*                             A picture, large                               */
/******************************************************************************/

// Where a kept picture came from, by its content: the same picture is kept for the film, the file and the name.
static QString sourceFile(const QByteArray& picture)
{
	return webPosterFile("source" + QString::fromLatin1(QCryptographicHash::hash(picture, QCryptographicHash::Sha1).toHex()));
}

static void rememberSource(const QByteArray& picture, const QString& address)
{
	QFile f(sourceFile(picture));
	if(!f.exists() && f.open(QIODevice::WriteOnly))
		f.write(address.toUtf8());
}

// The addresses of larger ones, to try in this order.
static QStringList largerAddresses(const QString& address)
{
	QString large = address;
	if(address.startsWith("https://image.tmdb.org/"))
		return { large.replace("/w185/", "/w780/") };
	static const QRegularExpression size("/([^/]*?)\\d+px-([^/]*)$");
	if(!address.contains("/thumb/") || !size.match(address).hasMatch())
		return {};
	large.replace(size, "/\\1960px-\\2");
	QString whole = address.left(address.lastIndexOf('/'));
	whole.replace("/thumb/", "/");
	static const QRegularExpression drawn("\\.(svg|pdf|tiff?|xcf)$", QRegularExpression::CaseInsensitiveOption);
	if(drawn.match(whole).hasMatch())
		return { large };
	// Posters under copyright are small files on one Wikipedia; the pictures all of them share may be huge.
	return address.contains("/wikipedia/commons/")? QStringList{ large, whole } : QStringList{ whole, large };
}

// A channel's picture has no other one; else a larger one may be found by the name.
static ShownPicture pictureOfFile(const QString& file_name, const RsFileHash& hash)
{
	QFile kept(downloadPosterFile(hash));
	ShownPicture p;
	if(!hash.isNull() && kept.open(QIODevice::ReadOnly))
		p.data = kept.readAll();
	else
		p.data = knownPosterFor(file_name, hash);
	if(channelPosterFor(file_name, hash).isEmpty())
		p.name = searchNameOf(file_name, &p.kind);
	return p;
}

static QTreeWidgetItem *rowOfPicture(const QTreeWidget *list, int column, const QPoint& pos)
{
	const int x = pos.x() - list->columnViewportPosition(column);
	return x >= 0 && x < list->iconSize().width() + 8? list->itemAt(pos) : nullptr;
}

// The same poster in two sizes, not another one of the same film.
static bool samePicture(const QPixmap& a, const QPixmap& b)
{
	if(a.isNull() || b.isNull() || qAbs(double(a.width()) / a.height() - double(b.width()) / b.height()) > 0.08)
		return false;
	static const int SIDE = 16, MAX_DIFFERENCE = 14;	// of 255
	const QImage x = a.toImage().scaled(SIDE, SIDE, Qt::IgnoreAspectRatio, Qt::SmoothTransformation).convertToFormat(QImage::Format_RGB32);
	const QImage y = b.toImage().scaled(SIDE, SIDE, Qt::IgnoreAspectRatio, Qt::SmoothTransformation).convertToFormat(QImage::Format_RGB32);
	int difference = 0;
	for(int i = 0; i < SIDE * SIDE; ++i)
	{
		const QRgb p = x.pixel(i % SIDE, i / SIDE), q = y.pixel(i % SIDE, i / SIDE);
		difference += qAbs(qRed(p) - qRed(q)) + qAbs(qGreen(p) - qGreen(q)) + qAbs(qBlue(p) - qBlue(q));
	}
	return difference < 3 * SIDE * SIDE * MAX_DIFFERENCE;
}

namespace
{
/// Over the whole window until a click or Esc: the small picture at once, the larger one when it comes.
class PictureView: public QWidget
{
public:
	PictureView(QWidget *window, const ShownPicture& picture): QWidget(window), mPressed(false)
	{
		setAttribute(Qt::WA_DeleteOnClose);
		setCursor(Qt::PointingHandCursor);
		mPicture.loadFromData(picture.data);
		setGeometry(window->rect());
		window->installEventFilter(this);
		show();
		raise();
		setFocus();

		QStringList larger;
		QFile source(sourceFile(picture.data));
		const bool known = source.open(QIODevice::ReadOnly);
		if(known)
			larger = largerAddresses(QString::fromUtf8(source.readAll()));
		if(!larger.isEmpty())
			get(larger);
		else if(picture.name.length() >= 3 && (!known || !tmdbKey().isEmpty()))
			lookUp(picture.name, picture.kind);
	}

protected:
	void paintEvent(QPaintEvent *) override
	{
		QPainter painter(this);
		painter.fillRect(rect(), QColor(0, 0, 0, 215));
		if(mPicture.isNull())
			return;
		// The same place for the small one and the large one.
		const QSize size = mPicture.size().scaled(this->size() - QSize(60, 60), Qt::KeepAspectRatio);
		const QRect place(QPoint((width() - size.width()) / 2, (height() - size.height()) / 2), size);
		if(mPicture.hasAlphaChannel())
			painter.fillRect(place, QColor("#D9DCE2"));	// logos are drawn for a white page
		painter.setRenderHint(QPainter::SmoothPixmapTransform);
		painter.drawPixmap(place, mPicture.scaled(size * devicePixelRatioF(), Qt::KeepAspectRatio, Qt::SmoothTransformation));
	}
	void mousePressEvent(QMouseEvent *) override { mPressed = true; }
	void mouseReleaseEvent(QMouseEvent *) override { if(mPressed) close(); }
	void keyPressEvent(QKeyEvent *event) override
	{
		if(event->key() == Qt::Key_Escape)
			close();
	}
	bool eventFilter(QObject *object, QEvent *event) override
	{
		if(object == parentWidget() && event->type() == QEvent::Resize)
			setGeometry(parentWidget()->rect());
		return QWidget::eventFilter(object, event);
	}

private:
	// Kept before the addresses were, or small where it came from: by its name, if that gives the same picture.
	void lookUp(const QString& name, const QString& kind)
	{
		QFile before(webPosterFile(name));
		const QByteArray kept = before.open(QIODevice::ReadOnly)? before.readAll() : QByteArray();
		before.close();
		auto found = [this,name,kept](const QPixmap& p)
		{
			QFile f(webPosterFile(name));
			if(p.isNull() || !f.open(QIODevice::ReadOnly))
				return;
			const QByteArray data = f.readAll();
			f.close();
			QPixmap other;
			if(other.loadFromData(data) && samePicture(mPicture, other))
			{
				QFile source(sourceFile(data));
				if(source.open(QIODevice::ReadOnly))
					get(largerAddresses(QString::fromUtf8(source.readAll())));
			}
			else if(!kept.isEmpty() && f.open(QIODevice::WriteOnly))
				f.write(kept);	// the lookup replaced it
		};
		tmdbPoster(name, kind, this, [this,name,kind,found](const QPixmap& p)
		{
			if(p.isNull())
				webPosterIn({ "en", "fr" }, name, kind, this, found);
			else
				found(p);
		});
	}

	void get(QStringList addresses)
	{
		if(addresses.isEmpty())
			return;
		const QString address = addresses.takeFirst();
		// One without that size answers with an error: the next one then, at once.
		torGetKept(QUrl(address), "large " + address, this, [this,addresses](const QByteArray& data)
		{
			QPixmap p;
			if(!p.loadFromData(data) || p.width() <= mPicture.width())
			{
				get(addresses);
				return;
			}
			mPicture = p;
			update();
		}, addresses.isEmpty()? 5 : 1);
	}

	QPixmap mPicture;
	bool mPressed;	// here: not the click that opened it
};

class PictureClick: public QObject
{
public:
	PictureClick(QWidget *widget, bool wait, std::function<ShownPicture(const QPoint&)> at): QObject(widget), mWidget(widget), mAt(at), mPressed(false)
	{
		mTimer.setSingleShot(true);
		mTimer.setInterval(wait? QApplication::doubleClickInterval() : 0);
		connect(&mTimer, &QTimer::timeout, this, [this]()
		{
			const ShownPicture p = mAt(mPos);
			if(!p.data.isEmpty())
				new PictureView(mWidget->window(), p);
		});
		widget->installEventFilter(this);
	}

protected:
	bool eventFilter(QObject *object, QEvent *event) override
	{
		if(event->type() == QEvent::MouseButtonPress || event->type() == QEvent::MouseButtonRelease)
		{
			const QMouseEvent *mouse = static_cast<QMouseEvent*>(event);
			const bool plain = mouse->button() == Qt::LeftButton && !(mouse->modifiers() & (Qt::ControlModifier | Qt::ShiftModifier));
			if(event->type() == QEvent::MouseButtonPress)
			{
				mPressed = plain;
				mPos = mouse->pos();
			}
			else if(mPressed && plain && (mouse->pos() - mPos).manhattanLength() < QApplication::startDragDistance())
				mTimer.start();
			if(event->type() == QEvent::MouseButtonRelease)
				mPressed = false;
		}
		else if(event->type() == QEvent::MouseButtonDblClick)
		{
			mTimer.stop();
			mPressed = false;
		}
		return QObject::eventFilter(object, event);
	}

private:
	QWidget *mWidget;
	std::function<ShownPicture(const QPoint&)> mAt;
	QTimer mTimer;
	QPoint mPos;
	bool mPressed;
};
}

static void enlargeOnClick(QWidget *widget, bool wait, std::function<ShownPicture(const QPoint&)> at)
{
	new PictureClick(widget, wait, at);
}

/******************************************************************************/
/*                                   Media                                    */
/******************************************************************************/

static const int ROLE_MEDIA = Qt::UserRole;	// index of the file, -1 for a series
static const int ROLE_MEDIA_KEY = Qt::UserRole + 1;
static const int ROLE_MEDIA_ID = Qt::UserRole + 3;	// the path of the file, the key of the series
static const int ROLE_MEDIA_NAME = Qt::UserRole + 2;	// still to look up on the web, else empty

SimpleMediaPage::SimpleMediaPage(QWidget *parent): QWidget(parent), mOnTile(nullptr), mTile(nullptr), mLookups(0), mLoading(false), mAgain(false)
{
	QVBoxLayout *l = new QVBoxLayout(this);
	l->addWidget(makeTitle(tr("My media")));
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
	mGrid->setSelectionMode(QAbstractItemView::ExtendedSelection);
	l->addWidget(mGrid, 1);

	QHBoxLayout *buttons = new QHBoxLayout;
	mDelete = new QPushButton(tr("Delete"));
	mDelete->setEnabled(false);
	mPlay = new QPushButton(tr("Play"));
	mPlay->setObjectName("primary");
	mPlay->setEnabled(false);
	mFolder = new QPushButton(tr("Open the folder"));
	mDeleteArchive = new QPushButton;
	mDeleteArchive->setToolTip(tr("What was extracted from it stays. Your friends can no longer download the archive from you."));
	mDeleteArchive->hide();
	buttons->addWidget(mPlay);
	buttons->addStretch(1);
	buttons->addWidget(mDeleteArchive);
	buttons->addWidget(mDelete);
	buttons->addWidget(mFolder);
	l->addLayout(buttons);

	addMenu(mGrid, { mPlay, mDelete, mDeleteArchive, mFolder });
	connect(mDeleteArchive, SIGNAL(clicked()), this, SLOT(deleteArchive()));
	connect(SimpleArchives::instance(), SIGNAL(changed()), this, SLOT(refresh()));
	QTimer *percent = new QTimer(this);
	connect(percent, SIGNAL(timeout()), this, SLOT(showUnpacking()));
	percent->start(1000);
	mGrid->viewport()->installEventFilter(this);
	connect(mGrid->verticalScrollBar(), SIGNAL(valueChanged(int)), this, SLOT(placeOnTile()), Qt::QueuedConnection);
	connect(mSearch, SIGNAL(textChanged(QString)), this, SLOT(fill()));
	connect(mBack, SIGNAL(clicked()), this, SLOT(back()));
	connect(mPlay, SIGNAL(clicked()), this, SLOT(open()));
	connect(mFolder, SIGNAL(clicked()), this, SLOT(openFolder()));
	connect(mDelete, SIGNAL(clicked()), this, SLOT(deleteSelected()));
	connect(mGrid, SIGNAL(itemDoubleClicked(QListWidgetItem*)), this, SLOT(open()));
	enlargeOnClick(mGrid->viewport(), true, [this](const QPoint& pos)
	{
		const QListWidgetItem *it = mGrid->itemAt(pos);
		if(!it || pos.y() > mGrid->visualItemRect(it).top() + POSTER_SIZE.height())
			return ShownPicture();
		const QString key = it->data(ROLE_MEDIA_KEY).toString();	// the episodes of a series have its poster
		for(const Media& m: mMedia)
			if(m.key == key && !m.music && m.path != m.archive)
				return pictureOfFile(QFileInfo(m.path).fileName(), RsFileHash());
		return ShownPicture();
	});
	connect(mGrid, SIGNAL(itemSelectionChanged()), this, SLOT(selectionChanged()));
}

static bool isCover(const QString& file)
{
	static const QRegularExpression cover("^(cover|folder|front|albumart.*|.*[ _(-](cover|front)\\)?)\\.(jpe?g|png)$", QRegularExpression::CaseInsensitiveOption);
	return cover.match(file).hasMatch();
}

// The songs of a folder are an album, "CD1" and "CD2" in it too. In a folder of several albums, or of several
// archives of one album, each is shown apart.
void SimpleMediaPage::placeInAlbums(std::vector<Media>& found, const std::map<QString,QString>& unpacked, const std::map<QString,QString>& pictures)
{
	static const QRegularExpression disc("^(cd|dis[ck]|disque|side|face|vol(ume)?)\\W*[0-9a-d]{1,2}\\b", QRegularExpression::CaseInsensitiveOption);
	std::map<QString,std::set<QString>> albums;	// first folder, the album folders in it
	std::vector<QString> folder(found.size());
	for(size_t i = 0; i < found.size(); ++i)
	{
		const Media& m = found[i];
		QStringList parts = QDir(m.top).relativeFilePath(m.path).split('/');
		parts.removeLast();
		if(!m.music || parts.isEmpty())
			continue;
		while(parts.size() > 1 && disc.match(parts.last()).hasMatch())
			parts.removeLast();
		folder[i] = m.top + '/' + parts.join('/');
		albums[m.top + '/' + parts.first()].insert(folder[i]);
	}
	for(size_t i = 0; i < found.size(); ++i)
	{
		Media& m = found[i];
		if(folder[i].isEmpty())
			continue;
		const QString first = m.top + '/' + folder[i].mid(m.top.length() + 1).section('/', 0, 0);
		const std::set<QString>& all = albums[first];
		// Songs beside the folders: these are parts of the album, unless they come from an archive.
		if(all.size() == 1 || (all.count(first) && !unpacked.count(folder[i])))
			folder[i] = first;
		m.series = true;
		m.name = QFileInfo(folder[i]).fileName();
		m.key = "album " + (folder[i] == first? m.name : folder[i].mid(m.top.length() + 1));
		if(!m.name.contains(' '))
			m.name.replace('_', ' ');

		for(QString d = QFileInfo(m.path).absolutePath(); m.cover.isEmpty() && d.length() > m.top.length(); d = QFileInfo(d).absolutePath())
			if(pictures.count(d))
				m.cover = pictures.at(d);
	}
}

// What is in the download folder now: files moved or deleted since are no longer there.
void SimpleMediaPage::refresh()
{
	if(!rsFiles || mLoading)
	{
		mAgain = mLoading;	// something changed since it started
		return;
	}
	mLoading = true;
	mAgain = false;
	const QStringList dirs = mediaFolders();
	const std::map<QString,QImage> covers = mCovers;
	QPointer<SimpleMediaPage> self(this);

	// A slow or sleeping disk must not freeze the window.
	RsThread::async([self,dirs,covers]()
	{
		std::vector<Media> found, archives;
		std::map<QString,QString> pictures;	// folder, its cover
		std::map<QString,QString> unpacked;	// folder, the archive it comes from
		QSet<QString> known;	// a folder may be inside another
		for(const QString& dir: dirs)
		{
			QDirIterator it(dir, QDir::Files, QDirIterator::Subdirectories);
			while(it.hasNext() && found.size() < 20000)
			{
				it.next();
				const QFileInfo f = it.fileInfo();
				if(known.contains(f.absoluteFilePath()) || f.absolutePath().contains(".extracting"))
					continue;
				known.insert(f.absoluteFilePath());
				if(isCover(f.fileName()))
				{
					QString& cover = pictures[f.absolutePath()];
					if(cover.isEmpty() || f.fileName().startsWith("cover", Qt::CaseInsensitive))
						cover = f.absoluteFilePath();
					continue;
				}
				if(SimpleUnpack::isArchive(f.fileName()) && SimpleArchives::available())
				{
					Media a;
					a.path = a.archive = f.absoluteFilePath();
					a.name = QFileInfo(SimpleUnpack::folderOf(a.path)).fileName().replace('_', ' ');
					a.key = "archive " + a.path;
					a.series = a.music = false;
					a.when = f.lastModified().toSecsSinceEpoch();
					a.size = 0;
					for(const QString& v: SimpleUnpack::volumes(a.path))
						a.size += QFileInfo(v).size();
					unpacked[SimpleUnpack::folderOf(a.path)] = a.path;
					archives.push_back(a);
					continue;
				}
				const bool song = SimpleMusic::isAudio(f.fileName());
				if(!song && !isVideo(f.fileName()))
					continue;
				QString kind;
				Media m;
				m.path = f.absoluteFilePath();
				m.name = searchNameOf(f.fileName(), &kind);
				m.series = !song && kind == "series";
				m.music = song;
				m.key = seriesKey(m.name);
				m.top = dir;
				m.when = f.lastModified().toSecsSinceEpoch();
				m.size = f.size();
				found.push_back(m);
			}
		}

		// What comes from an archive that is still there, and the archives with nothing to play in them.
		std::set<QString> with_media;
		for(Media& m: found)
			for(QString d = QFileInfo(m.path).absolutePath(); d.length() > m.top.length(); d = QFileInfo(d).absolutePath())
			{
				const auto from = unpacked.find(d);
				if(from == unpacked.end())
					continue;
				if(m.archive.isEmpty())
					m.archive = from->second;
				with_media.insert(from->second);
			}
		placeInAlbums(found, unpacked, pictures);
		for(const Media& a: archives)
			if(!with_media.count(a.path))
				found.push_back(a);

		std::map<QString,QImage> images;
		for(const Media& m: found)
			if(!m.cover.isEmpty() && !images.count(m.cover))
			{
				const auto kept = covers.find(m.cover);
				images[m.cover] = kept != covers.end()? kept->second : QImage(m.cover).scaled(POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation);
			}
		std::sort(found.begin(), found.end(), [](const Media& a, const Media& b) { return a.when > b.when; });
		RsQThreadUtils::postToObject([self,found,images]()
		{
			if(!self)
				return;
			self->mLoading = false;
			self->mMedia = found;
			self->mCovers = images;
			self->fill();
			if(self->mAgain)
				self->refresh();
		}, qApp);
	});
}

// The picture in the album's folder, else the one of the page it was downloaded from.
bool SimpleMediaPage::coverOf(const Media& m, QPixmap& cover) const
{
	const auto kept = mCovers.find(m.cover);
	if(kept != mCovers.end() && !kept->second.isNull())
		cover = QPixmap::fromImage(kept->second);
	return !cover.isNull() || cover.load(webPosterFile(m.key)) || cover.load(webPosterFile(m.key.section('/', 0, 0)));
}

QString SimpleMediaPage::archiveLabel(const Media& m)
{
	const QString state = SimpleArchives::instance()->inWords(m.path);
	return (state.isEmpty()? tr("Archive, %1").arg(misc::friendlyUnit(m.size)) : state) + "\n" + m.name;
}

void SimpleMediaPage::showUnpacking()
{
	for(int i = 0; isVisible() && i < mGrid->count(); ++i)
	{
		const int n = mGrid->item(i)->data(ROLE_MEDIA).toInt();
		if(n >= 0 && size_t(n) < mMedia.size() && mMedia[n].path == mMedia[n].archive && mGrid->item(i)->text() != archiveLabel(mMedia[n]))
			mGrid->item(i)->setText(archiveLabel(mMedia[n]));
	}
}

void SimpleMediaPage::fill()
{
	const QStringList words = plainWords(mSearch->text());
	std::set<QString> selected;
	for(const QListWidgetItem *it: mGrid->selectedItems())
		selected.insert(it->data(ROLE_MEDIA_ID).toString());
	mTile = nullptr;
	mGrid->clear();

	auto add = [this,&selected](const Media& m, int index, const QString& label, const QString& tip)
	{
		QPixmap p;
		const bool known = m.music? m.series && coverOf(m, p) : m.key.startsWith("archive ")? false : p.loadFromData(knownPosterFor(QFileInfo(m.path).fileName(), RsFileHash()));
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
		it->setData(ROLE_MEDIA_NAME, known || m.music || m.path == m.archive || (index >= 0 && m.series)? QString() : m.name);
		it->setData(ROLE_MEDIA_ID, index < 0? m.key : m.path);
		mGrid->addItem(it);
		if(selected.count(it->data(ROLE_MEDIA_ID).toString()))
			it->setSelected(true);
	};

	if(!mSeries.isEmpty())
	{
		const std::vector<int> episodes = together(mSeries);
		static const QRegularExpression number("S(\\d{1,2})[ ._-]*E(\\d{1,3})", QRegularExpression::CaseInsensitiveOption);
		for(int i: episodes)
		{
			const QString file = QFileInfo(mMedia[i].path).fileName();
			const QRegularExpressionMatch m = number.match(file);
			add(mMedia[i], i, mMedia[i].music? QFileInfo(file).completeBaseName() : m.hasMatch()? tr("Season %1, episode %2").arg(m.captured(1).toInt()).arg(m.captured(2).toInt()) : file, file);
		}
		mInfo->setText(episodes.empty()? QString() : (mMedia[episodes.front()].music? tr("%1: %2 songs. Double-click one to listen from there.") : tr("%1: %2 episodes. Double-click one to play it.")).arg(mMedia[episodes.front()].name).arg(episodes.size()));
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
			add(m, int(i), m.path == m.archive? archiveLabel(m) : m.name, file);
		else if(shown.insert(m.key).second)
			add(m, -1, m.name + " (" + (m.music? (episodes[m.key] == 1? tr("1 song") : tr("%1 songs").arg(episodes[m.key])) : episodes[m.key] == 1? tr("1 episode") : tr("%1 episodes").arg(episodes[m.key])) + ")", m.name);
	}
	mInfo->setText(mMedia.empty()? tr("Nothing yet: what you download shows here, ready to play.") :
	               mGrid->count()? tr("What you downloaded, the latest first. Double-click to play.") : tr("Nothing with these words."));
	selectionChanged();
	lookUpPosters();
}

void SimpleMediaPage::selectionChanged()
{
	const QList<QListWidgetItem*> items = mGrid->selectedItems();
	mPlay->setEnabled(items.size() == 1);
	mDelete->setEnabled(!items.isEmpty());
	const bool several = items.size() == 1 && items.first()->data(ROLE_MEDIA).toInt() < 0;
	mPlay->setText(!several? tr("Play") : items.first()->data(ROLE_MEDIA_KEY).toString().startsWith("album ")? tr("Songs") : tr("Episodes"));

	const Media *one = nullptr;	// the first file of the tile
	if(items.size() == 1)
	{
		const std::vector<int> files = several? together(items.first()->data(ROLE_MEDIA_KEY).toString()) : std::vector<int>{ items.first()->data(ROLE_MEDIA).toInt() };
		if(!files.empty() && size_t(files.front()) < mMedia.size())
			one = &mMedia[files.front()];
	}
	const bool archive = one && one->path == one->archive;
	if(archive)
	{
		const SimpleArchives::State state = SimpleArchives::instance()->stateOf(one->path);
		mPlay->setText(state == SimpleArchives::UNPACKED? tr("Open") : tr("Extract"));
		mPlay->setEnabled(state != SimpleArchives::WAITING && state != SimpleArchives::UNPACKING);
		mDelete->setEnabled(mPlay->isEnabled());
	}
	mArchive = one && !archive? one->archive : QString();
	mDeleteArchive->setVisible(!mArchive.isEmpty());
	mDeleteArchive->setEnabled(!mArchive.isEmpty());
	if(!mArchive.isEmpty())
	{
		qint64 size = 0;
		for(const QString& v: SimpleUnpack::volumes(mArchive))
			size += QFileInfo(v).size();
		mDeleteArchive->setText(tr("Delete the archive (%1)").arg(misc::friendlyUnit(size)));
	}

	// Play and Delete on the tile itself, at the bottom of the poster: the last one clicked if several are selected.
	QListWidgetItem *it = items.contains(mGrid->currentItem())? mGrid->currentItem() : items.isEmpty()? nullptr : items.first();
	if(mOnTile)
	{
		mOnTile->hide();
		mOnTile->deleteLater();	// one of its buttons may be what called this
		mOnTile = nullptr;
	}
	if(!it)
		return;
	mOnTile = new QWidget(mGrid->viewport());
	mOnTile->setObjectName("rowButtons");
	QHBoxLayout *row = new QHBoxLayout(mOnTile);
	row->setContentsMargins(0, 0, 0, 0);
	row->setSpacing(6);
	for(QPushButton *b: { mPlay, mDelete })
		if(b->isEnabled())
		{
			QPushButton *here = new QPushButton(b == mDelete && items.size() > 1? tr("Delete %1").arg(items.size()) : b->text());
			here->setObjectName("row");
			here->setFocusPolicy(Qt::NoFocus);
			connect(here, SIGNAL(clicked()), b, SLOT(click()));
			row->addWidget(here);
		}
	mTile = it;
	placeOnTile();
	mOnTile->show();
}

void SimpleMediaPage::placeOnTile()
{
	if(!mOnTile || !mTile)
		return;
	const QRect tile = mGrid->visualItemRect(mTile);
	const QSize size = mOnTile->sizeHint();
	mOnTile->setGeometry(tile.center().x() - size.width() / 2, tile.top() + POSTER_SIZE.height() - size.height() - 4, size.width(), size.height());
}

bool SimpleMediaPage::eventFilter(QObject *object, QEvent *event)
{
	// The tiles move when the list gets another width; they do after this event.
	if(object == mGrid->viewport() && event->type() == QEvent::Resize)
		QTimer::singleShot(0, this, SLOT(placeOnTile()));
	return QWidget::eventFilter(object, event);
}

void SimpleMediaPage::deleteSelected()
{
	// Paths, not rows: the list may change while the question is shown.
	QStringList paths;
	quint64 size = 0;
	QString name;
	auto take = [&paths,&size](const Media& m) { paths << m.path; size += m.size; };
	const QList<QListWidgetItem*> items = mGrid->selectedItems();
	for(const QListWidgetItem *it: items)
	{
		const int i = it->data(ROLE_MEDIA).toInt();
		name = it->toolTip();
		if(i >= 0 && size_t(i) < mMedia.size() && mMedia[i].path == mMedia[i].archive)
		{
			// All its files, and what came out of it: it would no longer be shown.
			const SimpleArchives::State state = SimpleArchives::instance()->stateOf(mMedia[i].path);
			if(state == SimpleArchives::WAITING || state == SimpleArchives::UNPACKING)
				continue;
			paths << SimpleUnpack::volumes(mMedia[i].path);
			size += mMedia[i].size;
			QDirIterator out(SimpleUnpack::folderOf(mMedia[i].path), QDir::Files | QDir::Hidden, QDirIterator::Subdirectories);
			while(out.hasNext())
			{
				paths << out.next();
				size += out.fileInfo().size();
			}
		}
		else if(i >= 0 && size_t(i) < mMedia.size())
			take(mMedia[i]);
		else if(i < 0)
			for(const Media& m: mMedia)
				if(m.series && m.key == it->data(ROLE_MEDIA_KEY).toString())
					take(m);
	}
	if(paths.isEmpty())
		return;

	QString question;
	if(paths.size() == 1)
		question = tr("Delete \"%1\" (%2) from this computer?").arg(QFileInfo(paths.first()).fileName(), misc::friendlyUnit(size));
	else if(items.size() == 1)
		question = (items.first()->data(ROLE_MEDIA_KEY).toString().startsWith("album ")? tr("Delete the %1 songs of \"%2\" (%3) from this computer?") : tr("Delete the %1 episodes of \"%2\" (%3) from this computer?")).arg(QString::number(paths.size()), name, misc::friendlyUnit(size));
	else
		question = tr("Delete these %1 files (%2) from this computer?").arg(QString::number(paths.size()), misc::friendlyUnit(size));
	if(QMessageBox::question(this, tr("Delete"), question + "\n\n" + tr("They cannot be brought back, only downloaded again."),
	                         QMessageBox::Yes | QMessageBox::No, QMessageBox::No) != QMessageBox::Yes)
		return;

	mDelete->setEnabled(false);
	removeFiles(paths);
}

void SimpleMediaPage::deleteArchive()
{
	if(mArchive.isEmpty())
		return;
	const QStringList paths = SimpleUnpack::volumes(mArchive);
	if(QMessageBox::question(this, tr("Delete"), tr("Delete the archive \"%1\" from this computer?").arg(QFileInfo(mArchive).fileName()) + "\n\n"
	                         + tr("What was extracted from it stays. Your friends can no longer download the archive from you."),
	                         QMessageBox::Yes | QMessageBox::No, QMessageBox::No) == QMessageBox::Yes)
		removeFiles(paths);
}

void SimpleMediaPage::removeFiles(const QStringList& paths)
{
	const QStringList tops = mediaFolders();
	QPointer<SimpleMediaPage> self(this);
	RsThread::async([self,paths,tops]()
	{
		QStringList failed;
		for(const QString& path: paths)
		{
			if(!QFile::remove(path) && QFileInfo::exists(path))
			{
				failed << QFileInfo(path).fileName();
				continue;
			}
			// The folders of a collection, once nothing is left in them.
			QString dir = QFileInfo(path).absolutePath();
			auto inside = [&tops](const QString& d) { return !tops.contains(d) && std::any_of(tops.begin(), tops.end(), [&d](const QString& t) { return d.startsWith(t + "/"); }); };
			while(inside(dir) && QDir().rmdir(dir))
				dir = QFileInfo(dir).absolutePath();
		}
		RsQThreadUtils::postToObject([self,failed,paths]()
		{
			if(!self)
				return;
			self->refresh();
			// The core says it has a file while it is in the list of the completed downloads or in the shared files.
			std::list<RsFileHash> hashes;
			rsFiles->FileDownloads(hashes);
			bool listed = false, unfinished_move = false;
			for(const RsFileHash& hash: hashes)
			{
				FileInfo info;
				if(!rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
					continue;
				unfinished_move = unfinished_move || info.downloadStatus == FT_STATE_FAILED;
				listed = listed || (info.downloadStatus == FT_STATE_COMPLETE && paths.contains(QFileInfo(QString::fromUtf8(info.path.c_str())).absoluteFilePath()));
			}
			if(listed && !unfinished_move && !SimpleUi::trial())	// it empties the whole list, which the classic interface shows
				rsFiles->FileClearCompleted();
			rsFiles->ForceDirectoryCheck();
			if(!failed.isEmpty())
				QMessageBox::warning(self, SimpleMediaPage::tr("Delete"), SimpleMediaPage::tr("Not deleted, maybe still open in a player:")
				                     + "\n" + failed.mid(0, 10).join("\n"));
		}, qApp);
	});
}

std::vector<int> SimpleMediaPage::together(const QString& key) const
{
	std::vector<int> files;
	for(size_t i = 0; i < mMedia.size(); ++i)
		if(mMedia[i].series && mMedia[i].key == key)
			files.push_back(int(i));
	std::sort(files.begin(), files.end(), [this](int a, int b)
	{
		const Media &m = mMedia[a], &n = mMedia[b];
		return m.music? m.path.compare(n.path, Qt::CaseInsensitive) < 0 :	// a folder in the album: its second disc
		       QFileInfo(m.path).fileName().compare(QFileInfo(n.path).fileName(), Qt::CaseInsensitive) < 0;
	});
	return files;
}

QListWidgetItem *SimpleMediaPage::selectedItem() const
{
	const QList<QListWidgetItem*> items = mGrid->selectedItems();
	return items.size() == 1? items.first() : nullptr;
}

void SimpleMediaPage::open()
{
	QListWidgetItem *it = selectedItem();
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
	if(size_t(i) >= mMedia.size())
		return;
	if(mMedia[i].path == mMedia[i].archive)
	{
		if(SimpleArchives::instance()->stateOf(mMedia[i].path) == SimpleArchives::UNPACKED)
			openUnpacked(mMedia[i].path);
		else
			SimpleArchives::instance()->unpack(mMedia[i].path);
		return;
	}
	QStringList play = { mMedia[i].path };
	if(mMedia[i].music && mMedia[i].series)
	{
		// A song of an album, then the next ones.
		play.clear();
		const std::vector<int> songs = together(mMedia[i].key);
		for(auto s = std::find(songs.begin(), songs.end(), i); s != songs.end(); ++s)
			play << mMedia[*s].path;
	}
	if(!startPlayer(play))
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
	QListWidgetItem *it = selectedItem();
	int i = it? it->data(ROLE_MEDIA).toInt() : -1;
	const std::vector<int> all = it && i < 0? together(it->data(ROLE_MEDIA_KEY).toString()) : std::vector<int>();
	if(!all.empty())
		i = all.front();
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

void SimpleSearchPage::askFilms(const QString& lang, const QString& query, bool series)
{
	// One question gives the titles, the years, the addresses of the posters and the titles in the other language.
	QStringList words;
	// Without quotes: "amant" also finds "Les Amants du Pont-Neuf" and "L'Amant".
	for(const QString& w: plainWordsKeepingAccents(query).split(' ', Qt::SkipEmptyParts))
		words << "intitle:" + w;
	const QString infobox = !series? (lang == "en"? QString("Infobox film") : QString::fromUtf8("Infobox Cinéma (film)"))
	                                        : (lang == "en"? QString("Infobox television") : QString::fromUtf8("Infobox Série télévisée|Infobox Série télévisée détaillée"));	// either
	const std::vector<std::pair<QString,QString>> items = {
		{ "action", "query" }, { "format", "json" }, { "generator", "search" },
		{ "gsrsearch", words.join(' ') + " hastemplate:\"" + infobox + "\"" }, { "gsrlimit", "50" },
		{ "prop", "pageimages|description|langlinks|info" }, { "piprop", "thumbnail" }, { "pithumbsize", "300" },
		{ "pilimit", "50" }, { "pilicense", "any" }, { "lllang", lang == "en"? "fr" : "en" }, { "lllimit", "50" } };
	QUrl url(QString("https://%1.wikipedia.org/w/api.php").arg(lang));
	QUrlQuery q;
	for(const auto& i: items)
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);

	const uint32_t films_id = mFilmsCount;
	torGet(url, this, [this,lang,series,films_id](const QByteArray& page_list)
	{
		if(mFilmsCount == films_id)
			addFilms(lang, series, page_list);
	});
}

// "American television sitcom", "The Office (série télévisée britannique)": as file names write it, else empty.
static QString countryIn(const QString& text)
{
	static const std::vector<std::pair<QString,QString>> countries = {
		{ "us", "american" }, { "us", "americaine" }, { "uk", "british" }, { "uk", "britannique" },
		{ "au", "australian" }, { "au", "australienne" }, { "ca", "canadian" }, { "ca", "canadienne" },
		{ "nz", "new zealand" }, { "nz", "neo zelandaise" } };
	const QString in = ' ' + plainWords(text).join(' ') + ' ';
	QString country;
	int first = in.length();
	for(const auto& c: countries)
	{
		const int at = in.indexOf(' ' + c.second + ' ');
		if(at >= 0 && at < first)
		{
			first = at;
			country = c.first;
		}
	}
	return country;
}

void SimpleSearchPage::addFilms(const QString& lang, bool series, const QByteArray& page_list)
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
		f.series = series;
		f.en = lang == "en"? title : other;
		f.fr = lang == "en"? other : title;
		f.year = year.match(page["description"].toString()).captured(0);
		if(f.year.isEmpty())
			f.year = year.match(title.mid(title.indexOf('(') + 1)).captured(0);
		if(series)
			f.country = countryIn(title + ' ' + other + ' ' + page["description"].toString());
		f.known = page["length"].toInt() / (lang == "en"? 1 : 10);	// the English pages first, they are the longer ones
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
		{ return o.series == f.series && ((!f.en.isEmpty() && o.en == f.en) || (!f.fr.isEmpty() && o.fr == f.fr)); });
		if(same == mFilms.end())
			mFilms.push_back(f);
		else
		{
			if(same->en.isEmpty()) same->en = f.en;
			if(same->fr.isEmpty()) same->fr = f.fr;
			if(same->year.isEmpty()) same->year = f.year;
			if(same->country.isEmpty()) same->country = f.country;
			same->known = std::max(same->known, f.known);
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
		recheckFilms();
		if(mPending == 0)
		{
			askEnglishPosters();
			mOtherTitles.clear();
			mOtherTitlesTimer->start(6000);
			const uint32_t films_id = mFilmsCount;
			QTimer::singleShot(5500, this, [this,films_id]()
			{
				static const int MOST = 12;
				if(mFilmsCount != films_id)
					return;
				const QStringList typed = plainWords(mQuery->text());
				for(const Film& f: mFilms)
					for(const QString& q: f.there? QStringList() : titleQueries(f))
						if(mOtherTitles.size() < MOST && q.contains(' ') && !hasWords(q, typed) && !mOtherTitles.contains(q))
							mOtherTitles << q;
			});
		}
	}
	else if(mPending == 0)
	{
		// The files may still name a series that Wikipedia does not know.
		static const int FILES_MS = 5000;
		recheckFilms();
		const uint32_t films_id = mFilmsCount;
		QTimer::singleShot(mKind == "films"? 0 : FILES_MS, this, [this,films_id]()
		{
			if(mFilmsCount == films_id && mFilms.empty())
				filmsFailed(SimpleUi::trial()? tr("Here are the files with these words.") : mFilmsRefused? tr("Wikipedia does not answer: here are the files with these words.") :
				            tr("No film or series with this name: here are the files with these words."));
		});
	}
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
			const QString thumbnail = info["thumburl"].toString();
			mFilms[film].picture = thumbnail.isEmpty()? info["url"].toString() : thumbnail;
			fetchPosters();
			return;
		}
		if(mFilms[film].picture.isEmpty())
			mFilms[film].picture = title_only;
		fetchPosters();
	});
}

namespace
{
// Thousands of files are compared with dozens of films: what a name or a title says is worked out once.
struct TitleWords { QString title; QStringList keys, words; };
struct FileWords { QString file; QStringList keys, words; QString joined; };
}

static TitleWords titleWords(const QString& page)
{
	static QHash<QString,TitleWords> known;
	auto it = known.find(page);
	if(it != known.end())
		return it.value();
	if(known.size() > 2000)
		known.clear();
	const QString t = withoutBrackets(page);
	return known.insert(page, { t, titleKeys(t), plainWords(t) }).value();
}

template<class F> static bool areNamesakes(const F& a, const F& b)
{
	if(!a.series || !b.series || a.guessed || b.guessed)
		return false;
	for(const QString& t: { a.en, a.fr })
		for(const QString& u: { b.en, b.fr })
			if(!t.isEmpty() && !u.isEmpty() && titleWords(t).words == titleWords(u).words)
				return true;
	return false;
}

void SimpleSearchPage::showFilms()
{
	if(mKind == "music")
	{
		showAlbums();
		return;
	}
	// The nearest to the words typed first: "L'Amant" before "Les Maris, les Femmes, les Amants". Then the best known.
	const QStringList typed = plainWords(mQuery->text());
	static const QStringList articles = { "the", "a", "an", "le", "la", "les", "un", "une", "l" };
	// Series guessed from the names of files ("zzgtv-breakingbad", "Los Simpson") only when Wikipedia has none.
	const bool known_series = std::any_of(mFilms.begin(), mFilms.end(), [](const Film& f) { return f.series && f.there && !f.guessed; });
	std::vector<std::pair<int,int>> order;
	for(size_t i = 0; i < mFilms.size(); ++i)
	{
		const Film& f = mFilms[i];
		if(!f.there || (f.guessed && known_series))
			continue;
		// "Gravity.mkv" may be of 2009 or of 2013: of the one that has other files, with their year.
		const QStringList keys = titleWords(f.en.isEmpty()? f.fr : f.en).keys;
		if(!f.sure && std::any_of(mFilms.begin(), mFilms.end(), [&keys](const Film& o)
		   { return o.sure && !o.series && (titleWords(o.en).keys == keys || titleWords(o.fr).keys == keys); }))
			continue;
		int extra = 0;
		for(const QString& w: plainWords(shownTitle(mFilms[i])))
			extra += typed.contains(w)? 0 : articles.contains(w)? 0 : 1;
		order.push_back({ extra, int(i) });
	}
	std::stable_sort(order.begin(), order.end(), [this](const std::pair<int,int>& a, const std::pair<int,int>& b)
	{ return a.first != b.first? a.first < b.first : mFilms[a.second].known > mFilms[b.second].known; });

	const int scrolled = mGrid->verticalScrollBar()->value();
	mGrid->clear();
	for(const auto& o: order)
	{
		const int i = o.second;
		const Film& f = mFilms[i];
		QListWidgetItem *it = new QListWidgetItem(QIcon(posterOfFilm(f)), shownTitle(f) + (f.year.isEmpty()? QString() : " (" + f.year + ")")
		                                          + (f.series && mKind == "all"? "\n" + tr("Series") : QString()));
		it->setData(Qt::UserRole, i);
		it->setSizeHint(mGrid->gridSize());	// room for two lines of title, whatever the first film's needs
		it->setToolTip(f.title(false) + (f.fr.isEmpty() || f.title(true) == f.title(false)? QString() : "\n" + f.title(true)));
		mGrid->addItem(it);
	}
	// Then the posts of the followed channels, but for the films and series that are already there.
	for(const SimpleNewsPage::Tile& t: mNews->tiles())
	{
		const QString name = seriesName(t.title);
		if(std::any_of(mFilms.begin(), mFilms.end(), [&name](const Film& f)
		{ return sameTitle(name, withoutBrackets(f.en)) || sameTitle(name, withoutBrackets(f.fr)); }))
			continue;
		QListWidgetItem *it = new QListWidgetItem(QIcon(t.poster), t.title);
		it->setData(Qt::UserRole, -1);
		it->setData(Qt::UserRole + 1, t.post);
		it->setSizeHint(mGrid->gridSize());
		it->setToolTip(t.title);
		mGrid->addItem(it);
	}
	if(mFilm < 0)
		mInfo->setText(mGrid->count()? tr("Click a poster to see its files.") :
		               mFilmsSince.elapsed() < NO_FILM_MS? tr("Searching...") :
		               tr("No file of a film or series with this name so far."));
	mGrid->verticalScrollBar()->setValue(scrolled);
}

void SimpleSearchPage::fetchPosters()
{
	static const int AT_ONCE = 3;
	for(size_t i = 0; i < mFilms.size(); ++i)
		if(mFilms[i].there && mFilms[i].wide)
			findPosterOnPage(i);
	for(size_t i = 0; i < mFilms.size() && mPosterDownloads < AT_ONCE; ++i)
	{
		if(!mFilms[i].there || mFilms[i].picture.isEmpty() || !mFilms[i].data.isEmpty())
			continue;
		const QString address = mFilms[i].picture;
		const QString kept = webPosterFile("film" + QString::fromLatin1(QCryptographicHash::hash(address.toUtf8(), QCryptographicHash::Sha1).toHex()));
		mFilms[i].picture.clear();	// asked
		mFilms[i].asked = mFilms[i].looked = true;

		auto show = [this,i,address](const QByteArray& data)
		{
			QPixmap p;
			if(!p.loadFromData(data))
				return false;
			mFilms[i].data = data;
			rememberSource(data, address);
			for(int row = 0; row < mGrid->count(); ++row)
				if(mGrid->item(row)->data(Qt::UserRole).toInt() == int(i))
					mGrid->item(row)->setIcon(QIcon(posterOfFilm(mFilms[i])));
			if(mFilm == int(i))
				setPoster(mFilmPoster, posterOfFilm(mFilms[i]).scaled(DETAILS_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation), mFilms[i].data);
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
	lookUpPosters();
}

// No picture on the pages of Wikipedia: looked up by name, as for the downloads.
void SimpleSearchPage::lookUpPosters()
{
	static const int AT_ONCE = 2;
	for(size_t i = 0; i < mFilms.size() && mPosterLookups < AT_ONCE; ++i)
	{
		Film& f = mFilms[i];
		if(!f.there || !f.asked || f.looked || !f.picture.isEmpty() || !f.data.isEmpty())
			continue;
		f.looked = true;
		const QString name = withoutBrackets(f.fr.isEmpty()? f.en : f.fr);
		const uint32_t films_id = mFilmsCount;
		++mPosterLookups;
		webPoster(name, f.series? "series" : "films", this, [this,i,name,films_id](const QPixmap& p)
		{
			--mPosterLookups;
			if(mFilmsCount != films_id)
				return;
			QFile kept(webPosterFile(name));	// the whole picture, p is a small one
			if(!p.isNull() && mFilms[i].data.isEmpty() && kept.open(QIODevice::ReadOnly))
			{
				mFilms[i].data = kept.readAll();
				showFilms();
				if(mFilm == int(i))
					setPoster(mFilmPoster, posterOfFilm(mFilms[i]).scaled(DETAILS_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation), mFilms[i].data);
			}
			// Later: a kept picture calls back at once, from inside the loop.
			QTimer::singleShot(0, this, [this]() { lookUpPosters(); });
		});
	}
}

void SimpleSearchPage::filmsFailed(const QString& why)
{
	++mFilmsCount;	// a late answer does not replace the files
	searchFiles(typedQueries());
	mInfo->setText(why);
}

QStringList SimpleSearchPage::typedQueries() const
{
	QStringList queries;
	for(const QString& q: { plainWordsKeepingAccents(mQuery->text()), plainWords(mQuery->text()).join(' ') })
		if(!q.isEmpty() && !queries.contains(q))
			queries << q;
	return queries;
}

// File names have either title, seldom the article; the accents or not, and one is not found by the other.
QStringList SimpleSearchPage::titleQueries(const Film& f) const
{
	static const QRegularExpression article("^(the|a|an|le|la|les|un|une|l) ");
	QStringList queries;
	for(const QString& t: { f.en, f.fr })
		for(QString q: { plainWordsKeepingAccents(withoutBrackets(t)), plainWords(withoutBrackets(t)).join(' ') })
		{
			q.remove(article);
			if(!q.isEmpty() && !queries.contains(q))
				queries << q;
		}
	return queries;
}

// Films answered later than the files: compared with all the files again.
void SimpleSearchPage::recheckFilms()
{
	mNamesSeen.clear();
	mUnknownSeries.clear();
	mArrived.clear();
	// A better known series of the same name may have come since.
	for(Film& f: mFilms)
		if(f.there && std::any_of(mFilms.begin(), mFilms.end(), [&f](const Film& o) { return &o != &f && areNamesakes(o, f); }))
			f.there = f.sure = false;
	for(const QString& q: mQueries)
	{
		const auto kept = mKeptSearches.find(q);
		if(kept != mKeptSearches.end())
			mArrived.insert(mArrived.end(), kept->second.files.begin(), kept->second.files.end());
	}
	if(!mArrived.empty())
		mArrivedTimer->start();
}

// A file with an episode number that is of no series Wikipedia gave: its name says which series it is.
void SimpleSearchPage::noteUnknownSeries(const QString& file)
{
	int season = 0, episode = 0;
	if(!episodeOf(file, season, episode))
		return;
	static const QRegularExpression number("(?<![A-Za-z0-9])(S\\d{1,2}[ ._-]*E\\d{1,3}|\\d{1,2}x\\d{2,3})", QRegularExpression::CaseInsensitiveOption);
	static const QRegularExpression team("^\\s*(\\[[^\\]]*\\]|\\([^)]*\\))");
	QString name = file.left(number.match(file).capturedStart());
	name.remove(team);
	name = seriesName(name.replace(QRegularExpression("[._]+"), " ").simplified());
	if(name.length() < 2 || !hasWords(name, plainWords(mQuery->text())))
		return;
	auto& unknown = mUnknownSeries[seriesKey(name)];
	unknown.first = name;
	unknown.second.insert(1000 * season + episode);
}

// Once Wikipedia has answered; two episodes at least, a single file may have a wrong name.
bool SimpleSearchPage::addUnknownSeries()
{
	if(mPending > 0)
		return false;
	bool added = false;
	for(auto it = mUnknownSeries.begin(); it != mUnknownSeries.end(); )
	{
		if(it->second.second.size() < 2)
		{
			++it;
			continue;
		}
		Film f;
		f.en = it->second.first;
		f.series = f.there = f.sure = f.asked = f.guessed = true;
		mFilms.push_back(f);
		added = true;
		it = mUnknownSeries.erase(it);
	}
	return added;
}

void SimpleSearchPage::lookForFilms()
{
	if(mKind == "music")
	{
		lookForAlbums();
		return;
	}
	static const int AT_ONCE_MS = 40;	// thousands of files: the window stays alive
	QElapsedTimer spent;
	spent.start();

	bool more = false;
	while(!mArrived.empty() && spent.elapsed() < AT_ONCE_MS)
	{
		const QString name = QString::fromUtf8(mArrived.back().name.c_str());
		mArrived.pop_back();
		if(!isVideo(name) || !mNamesSeen.insert(name).second)
			continue;
		bool known = false;
		for(size_t i = 0; i < mFilms.size(); ++i)
		{
			Film& f = mFilms[i];
			if((f.sure && !f.series) || !isFileOf(f, name))
				continue;
			known = known || f.series;
			if(f.sure)
				continue;
			const bool sure = f.series || f.year.isEmpty() || name.contains(f.year);
			more = more || !f.there || sure;
			f.there = true;
			f.sure = sure;
		}
		if(!known && mKind != "films")
			noteUnknownSeries(name);
	}
	more = addUnknownSeries() || more;
	if(!mArrived.empty())
		QTimer::singleShot(5, this, SLOT(showArrived()));
	if(more)
	{
		showFilms();
		fetchPosters();
	}
}

// A film whose files have its title in the other language only: "The Lover" when "amant" was typed. One search at a
// time, for the nearest films that have no file yet; not for a single word, which thousands of files have.
void SimpleSearchPage::searchOtherTitles()
{
	if(mFilm >= 0 || mViews->currentIndex() != 0)
		return;
	if(mOtherTitles.isEmpty())
		return;
	useQueries({ mOtherTitles.takeFirst() });
	if(!mOtherTitles.isEmpty())
		mOtherTitlesTimer->start(1500);
}

void SimpleSearchPage::openFilm(QListWidgetItem *item)
{
	const int i = item? item->data(Qt::UserRole).toInt() : -1;
	if(item && i < 0)
	{
		mNews->openPost(item->data(Qt::UserRole + 1).toInt());
		return;
	}
	if(i < 0 || size_t(i) >= mFilms.size())
		return;
	mFilm = i;
	const Film& f = mFilms[i];
	const QString shown = shownTitle(f);
	clearDetails();
	setPoster(mFilmPoster, posterOfFilm(f).scaled(DETAILS_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation), f.data);
	mDetails->show();
	mFilmTitle->setText(f.year.isEmpty() || f.album? shown : shown + " (" + f.year + ")");	// the year of an album is under its title

	QStringList queries = titleQueries(f) + typedQueries();	// the second ones are already answered
	if(f.album)
	{
		// "The Wall": one word, that thousands of files have. With the artist then.
		const QString title = plainWords(withoutBrackets(f.music.title)).join(' ');
		queries = typedQueries();
		queries.prepend(title.contains(' ')? title : (plainWords(f.music.artist).join(' ') + ' ' + title).trimmed());
		SeasonInfo& songs = mSeasonInfo[1];
		for(int i = 0; i < f.music.tracks.size(); ++i)
			songs.episodes[i + 1].title = f.music.tracks[i];
	}
	mEpisodes->headerItem()->setText(EP_COL_NAME, f.album? tr("Song") : tr("Episode"));
	mResults->sortByColumn(SEARCH_COL_SOURCES, Qt::DescendingOrder);
	searchFiles(queries);
	askDetails();
}

void SimpleSearchPage::backToFilms()
{
	++mSearchCount;
	mRetryTimer->stop();
	mFilm = -1;
	mAllFiles = false;
	mHidden.clear();
	mOthers->hide();
	mBack->hide();
	clearDetails();
	mFilmTitle->clear();
	mViews->setCurrentIndex(0);
	mArrived.clear();
	mQueries.clear();
	mSends = 0;
	useQueries(typedQueries());
	showFilms();
	fetchPosters();
}

static const FileWords& fileWords(const QString& file)
{
	static FileWords last;	// asked for each film in turn
	if(last.file != file)
	{
		const QStringList words = plainWords(file);
		last = { file, titleKeys(searchNameOf(file, nullptr)), words, ' ' + words.join(' ') + ' ' };
	}
	return last;
}

// "The Office" is an American series and a British one. The country or the year after the name tells which: "The.Office.UK.S01E01",
// "The Office (2005) S01E01". Without them, the best known one.
bool SimpleSearchPage::isOfThisNamesake(const Film& f, const QString& file) const
{
	static const QRegularExpression number("(?<![A-Za-z0-9])(S\\d{1,2}[ ._-]*E\\d{1,3}|\\d{1,2}x\\d{2}|saison|season|int.grale|complete|episode|.pisode)",
	                                       QRegularExpression::CaseInsensitiveOption);
	static const QRegularExpression is_year("^(19|20)\\d{2}$");
	static const QStringList countries = { "us", "uk", "gb", "au", "ca", "nz" };
	const QStringList before = plainWords(file.left(number.match(file).capturedStart()));
	QStringList title;
	for(const QString& page: { f.en, f.fr })
		title += titleWords(page).words;
	QString country;
	int year = 0;
	for(int i = 1; i < before.size(); ++i)	// "This Is Us": a word of the title is no country
	{
		if(title.contains(before[i]))
			continue;
		if(countries.contains(before[i]))
			country = before[i] == "gb"? QString("uk") : before[i];
		else if(before[i].contains(is_year))
			year = before[i].toInt();
	}
	if(!country.isEmpty() && !f.country.isEmpty() && country != f.country)
		return false;

	auto fits = [&country,year](const Film& o)
	{
		if(!country.isEmpty() && o.country == country)
			return 2;
		return year && !o.year.isEmpty() && qAbs(o.year.toInt() - year) <= 1? 1 : 0;
	};
	const int fit = fits(f);
	for(const Film& o: mFilms)
		if(&o != &f && areNamesakes(o, f) && (fits(o) > fit || (fits(o) == fit && o.known > f.known)))
			return false;
	return true;
}

// Its title and nothing more, or its title and its year: "Matrix Reloaded 2003" is not "The Matrix" (1999).
bool SimpleSearchPage::isFileOf(const Film& f, const QString& file) const
{
	if(!isVideo(file))
		return false;
	const FileWords& in = fileWords(file);

	// A film's file that has another year is another film: "Matrix [4] Resurrections (2021)" is not "The Matrix"
	// (1999). One year apart is the same: made one year, shown the next.
	if(!f.series && !f.year.isEmpty())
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
	// An episode is no film: "Kingdom.S01E01" is not "The Kingdom" (2007).
	static const QRegularExpression of_series("(?<![A-Za-z0-9])(S\\d{1,2}([ ._-]*E\\d{1,3})?|\\d{1,2}x\\d{2,3})(?![A-Za-z0-9])", QRegularExpression::CaseInsensitiveOption);
	static const QRegularExpression season("(?<![A-Za-z])(season|saison)[ ._-]*\\d", QRegularExpression::CaseInsensitiveOption);
	static const QRegularExpression season_word("season|saison", QRegularExpression::CaseInsensitiveOption);	// "Open Season 2"
	if(!f.series && (of_series.match(file).hasMatch() || (season.match(file).hasMatch() && !(f.en + ' ' + f.fr).contains(season_word))))
		return false;

	static const QRegularExpression episode("S\\d{1,2}[ ._-]*E\\d{1,3}|\\d{1,2}x\\d{2}|saison|season|int.grale|complete|episode|.pisode",
	                                        QRegularExpression::CaseInsensitiveOption);
	static const QStringList articles = { "the", "a", "an", "le", "la", "les", "un", "une", "l" };
	for(const QString& page: { f.en, f.fr })
	{
		const TitleWords title = titleWords(page);
		const QString t = title.title;
		if(t.isEmpty())
			continue;
		// Without an episode number, it is the film of that name rather than the series.
		if(sameKeys(in.keys, title.keys) && (!f.series || episode.match(file).hasMatch()))
			return !f.series || isOfThisNamesake(f, file);
		QStringList words = title.words;
		if(words.size() > 1 && articles.contains(words.front()))
			words.removeFirst();
		// Whole words: "Andor" is not in "Pandora".
		const QStringList& in_file = in.words;
		bool all = !words.isEmpty();
		for(const QString& w: words)
			all = all && in_file.contains(w);
		if(!all)
			continue;

		// "Defying.Gravity.S01E01" has the words of "Gravity", but it is of the longer title found by the same search.
		bool of_longer = false;
		for(const Film& g: mFilms)
			for(const QString& u: g.guessed? QStringList() : QStringList{ g.en, g.fr })
			{
				QStringList longer = titleWords(u).words;
				if(longer.size() > 1 && articles.contains(longer.front()))
					longer.removeFirst();	// "The Simpsons" is not longer than "Simpsons"
				if(longer.size() <= words.size())
					continue;
				bool has = true;
				for(const QString& w: words)
					has = has && longer.contains(w);
				of_longer = of_longer || (has && in.joined.contains(' ' + longer.join(' ') + ' '));
			}
		if(of_longer)
			continue;
		if(!f.series)
		{
			if(f.year.isEmpty() || !file.contains(f.year))
				continue;
			if(words.size() > 1)
				return true;
			// One word is in many names: it comes first then. "Indiana Jones et le royaume..." is not "Le Royaume".
			QString name_only = file;
			name_only.remove(QRegularExpression("^\\s*(\\[[^\\]]*\\]|\\([^)]*\\))"));	// "[team] Name"
			for(const QString& w: plainWords(name_only))
				if(w == words.front())
					return true;
				else if(!articles.contains(w) && !w.contains(QRegularExpression("^\\d+$")))
					break;
			continue;
		}

		// The name of a series comes before the number of the episode; after it, it is the title of an episode of
		// another series: "Outlaw Star - s01e22 - Gravity Jailbreak".
		const QRegularExpressionMatch m = episode.match(file);
		if(!m.hasMatch())
			continue;
		QString name_part = file.left(m.capturedStart());
		name_part.remove(QRegularExpression("^\\s*(\\[[^\\]]*\\]|\\([^)]*\\))"));	// "[team] Name"
		QStringList before = plainWords(name_part);
		if(before.isEmpty())	// "1x01 - Name"
			before = plainWords(file.mid(m.capturedEnd()));
		if(words.size() > 1)
		{
			if((' ' + before.join(' ') + ' ').contains(' ' + words.join(' ') + ' '))
				return isOfThisNamesake(f, file);
			continue;
		}
		// One word is in many names: the whole name then, but for an article, a year and a country: "Shameless.US".
		if(before.size() > 1 && articles.contains(before.front()))
			before.removeFirst();
		bool only = !before.isEmpty() && before.front() == words.front();
		for(int i = 1; i < before.size(); ++i)
			only = only && before[i].contains(QRegularExpression("^(\\d+|us|uk|gb|au|ca|nz)$"));
		if(only)
			return isOfThisNamesake(f, file);
	}
	return false;
}

void SimpleSearchPage::showCount()
{
	const bool album = albumView();
	const int files = seriesView()? mEpisodeFiles.size() : mResults->topLevelItemCount();
	std::set<RsFileHash> others;
	for(const Found& o: mHidden)
		others.insert(o.hash);

	if(files && album && mSeason == ALBUM_COPIES)
		mInfo->setText(tr("%1 files found. Each line is one copy of the album, its files were made together.").arg(files));
	else if(files && album)
		mInfo->setText(tr("%1 files found. Download takes the best one of each song, Choose shows the others.").arg(files));
	else if(files && seriesView())
		mInfo->setText(tr("%1 files found. Download takes the best one in your language, Choose shows the others.").arg(files));
	else if(files)
		mInfo->setText(tr("%1 files found.").arg(files));
	else if(!others.empty())
		mInfo->setText(album? tr("No file of this album so far.") : tr("No file with exactly this title so far."));
	mOthers->setText(tr("Show %1 other files with these words").arg(others.size()));
	mOthers->setVisible(!others.empty());
}

void SimpleSearchPage::showOthers()
{
	const std::vector<Found> others = mHidden;
	mHidden.clear();
	mResults->setSortingEnabled(false);
	for(const Found& o: others)
		if(seriesView())
			addEpisodeFile(o, true);
		else
			addResult(o.hash, o.name, o.size, o.query);
	mResults->setSortingEnabled(true);
	mButtonsTimer->start();
	if(seriesView())
	{
		mSeason = SEASON_OTHER;
		mSeasonChosen = true;
		mEpisodes->clear();
		showSeasons();
	}
	showCount();
}

/******************************************************************************/
/*                         Search: the music, by album                        */
/******************************************************************************/

void SimpleSearchPage::searchAlbums(const QString& query)
{
	mViews->setCurrentIndex(0);
	mInfo->setText(tr("Searching..."));
	mFilmsRefused = false;
	mPosterDownloads = 0;
	mPending = 2;
	mFilmsSince.start();
	mSends = 0;
	useQueries(typedQueries());
	askAlbums("en", query);
	askAlbums("fr", query);

	const uint32_t films_id = mFilmsCount;
	QTimer::singleShot(60000, this, [this,films_id]()
	{
		if(mFilmsCount == films_id && mPending > 0)
		{
			mPending = 0;
			albumsAnswered();
		}
	});
}

// The albums whose page has these words: by this artist, or of this name. Their pictures and years at once, the
// songs with the pages themselves, a few at a time.
void SimpleSearchPage::askAlbums(const QString& lang, const QString& query)
{
	const bool french = lang == "fr";
	const QString infobox = french? QString::fromUtf8("Infobox Musique (œuvre)") : QString("Infobox album");
	QUrl url(QString("https://%1.wikipedia.org/w/api.php").arg(lang));
	QUrlQuery q;
	for(const auto& i: std::vector<std::pair<QString,QString>>{ { "action", "query" }, { "format", "json" }, { "generator", "search" },
	        { "gsrsearch", plainWordsKeepingAccents(query) + (french? " album" : "") + " hastemplate:\"" + infobox + "\"" }, { "gsrlimit", "50" },
	        { "prop", "pageimages|description" }, { "piprop", "thumbnail" }, { "pithumbsize", "300" }, { "pilimit", "50" }, { "pilicense", "any" } })
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);

	const uint32_t films_id = mFilmsCount;
	torGetKept(url, "albums " + lang + " " + query.toLower(), this, [this,lang,films_id](const QByteArray& data)
	{
		if(mFilmsCount != films_id)
			return;
		if(data.isEmpty())
			mFilmsRefused = true;
		static const QRegularExpression year("\\b(19|20)\\d{2}\\b"), no_album("\\b(chanson|single|film|song)\\b"), album("\\b(album|EP|soundtrack|box set|compilation)\\b", QRegularExpression::CaseInsensitiveOption);
		std::map<QString,Film> albums;
		std::map<int,QString> order;
		const QJsonObject pages = QJsonDocument::fromJson(data).object()["query"].toObject()["pages"].toObject();
		for(const QJsonValue& v: pages)
		{
			const QJsonObject page = v.toObject();
			const QString title = page["title"].toString(), about = page["description"].toString();
			if(no_album.match(about).hasMatch() && !album.match(about).hasMatch())
				continue;
			Film f;
			f.series = f.album = f.asked = f.looked = true;
			(lang == "en"? f.en : f.fr) = title;
			f.year = year.match(about).captured(0);
			f.picture = page["thumbnail"].toObject()["source"].toString();
			f.music.title = title;
			f.music.kind = about;
			albums[title] = f;
			order[page["index"].toInt()] = title;
		}
		QStringList titles;
		for(const auto& o: order)
			titles << o.second;
		RsInfo() << "Album search: " << lang.toStdString() << ".wikipedia.org " << (data.isEmpty()? "refused" : "answered") << ", " << titles.size() << " pages";
		askAlbumPages(lang, titles, albums);
	});
}

void SimpleSearchPage::askAlbumPages(const QString& lang, const QStringList& titles, std::map<QString,Film> albums)
{
	static const int AT_ONCE = 10;
	if(titles.isEmpty())
	{
		if(mPending > 0 && --mPending == 0)
			albumsAnswered();
		return;
	}
	const QStringList now = titles.mid(0, AT_ONCE), later = titles.mid(AT_ONCE);
	QUrl url(QString("https://%1.wikipedia.org/w/api.php").arg(lang));
	QUrlQuery q;
	for(const auto& i: std::vector<std::pair<QString,QString>>{ { "action", "query" }, { "format", "json" }, { "prop", "revisions" },
	        { "rvprop", "content" }, { "rvslots", "main" }, { "titles", now.join('|') } })
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);

	const uint32_t films_id = mFilmsCount;
	torGetKept(url, "album pages " + lang + " " + now.join('|'), this, [this,lang,later,albums,films_id](const QByteArray& data)
	{
		if(mFilmsCount != films_id)
			return;
		const QStringList typed = SimpleMusic::key(mQuery->text()).split(' ', Qt::SkipEmptyParts);
		static const QRegularExpression year("\\b(19|20)\\d{2}\\b"), not_studio(QString::fromUtf8("live|compil|best|public|coffret|bande originale|single|\\bEP\\b|box"), QRegularExpression::CaseInsensitiveOption);
		for(const QJsonValue& v: QJsonDocument::fromJson(data).object()["query"].toObject()["pages"].toObject())
		{
			const QJsonObject page = v.toObject();
			const auto known = albums.find(page["title"].toString());
			const QString text = page["revisions"].toArray().first().toObject()["slots"].toObject()["main"].toObject()["*"].toString();
			if(known == albums.end() || text.isEmpty() || SimpleMusic::infobox(text, "charte").contains("chanson"))
				continue;
			Film f = known->second;
			SimpleMusic::Album& a = f.music;
			a.artist = SimpleMusic::infobox(text, "artist|artiste");
			a.kind = SimpleMusic::infobox(text, "type|album type") + ' ' + a.kind;
			if(lang == "fr" && !not_studio.match(a.kind + ' ' + a.title).hasMatch())
				a.kind += " studio";	// the French pages say what is not a studio album only
			a.tracks = SimpleMusic::tracksOf(text);
			if(f.year.isEmpty())
				f.year = year.match(SimpleMusic::infobox(text, "released|sorti")).captured(0);
			a.year = f.year;
			a.prepare();

			// Pages also mention other artists: only the albums of the words typed.
			const QString whose = ' ' + SimpleMusic::key(a.artist) + ' ' + a.titleKey + ' ';
			if(std::any_of(typed.begin(), typed.end(), [&whose](const QString& w) { return !whose.contains(w); }))
				continue;
			auto same = std::find_if(mFilms.begin(), mFilms.end(), [&a](const Film& o)
			{ return o.music.titleKey == a.titleKey && (o.music.artistKey.contains(a.artistKey) || a.artistKey.contains(o.music.artistKey)); });
			if(same == mFilms.end())
				mFilms.push_back(f);
			else
			{
				if(same->en.isEmpty()) same->en = f.en;
				if(same->fr.isEmpty()) same->fr = f.fr;
				if(same->picture.isEmpty() && same->data.isEmpty()) same->picture = f.picture;
				if(lang == "en") same->music.kind = a.kind;	// says live or compilation more often
			}
		}
		lookForAlbums();
		askAlbumPages(lang, later, albums);
	});
}

// Both Wikipedias have answered: what is left may still name its album.
void SimpleSearchPage::albumsAnswered()
{
	lookForAlbums();
	static const int FILES_MS = 12000, NO_FILES_MS = 45000;
	const uint32_t films_id = mFilmsCount;
	QTimer::singleShot(FILES_MS, this, [this,films_id]()
	{
		if(mFilmsCount != films_id || mFilm >= 0 || mViews->currentIndex() != 0)
			return;
		const bool none = std::none_of(mFilms.begin(), mFilms.end(), [](const Film& f) { return f.there; }) && mNews->tiles().empty();
		if(none && mMusic.isEmpty() && mFilmsSince.elapsed() < NO_FILES_MS)
			albumsAnswered();	// just started, the friends are not there yet: their files will be
		else if(none)
			filmsFailed(SimpleUi::trial()? tr("Here are the songs with these words.") : mFilmsRefused? tr("Wikipedia does not answer: here are the songs with these words.") :
			                           tr("No album with these words: here are the songs."));
		else
			showAlbums();
	});
}

void SimpleSearchPage::placeInAlbums(MusicFile& file, size_t first)
{
	for(size_t i = first; i < mFilms.size(); ++i)
	{
		Film& f = mFilms[i];
		const SimpleMusic::Place place = file.parts.placeIn(f.music, file.size);
		if(place.whole)
			++f.whole;
		else if(place.track >= 0)
		{
			f.found.insert(place.track);
			f.stated += place.stated? 1 : 0;
		}
		else
			continue;
		file.albums.insert(int(i));
	}
}

// Which albums the files are of. A few milliseconds at a time: the window stays alive.
void SimpleSearchPage::lookForAlbums()
{
	static const int AT_ONCE_MS = 40;
	QElapsedTimer spent;
	spent.start();

	// New albums: the files already there are compared with them.
	if(mAlbumsPlaced < mFilms.size())
	{
		for(MusicFile& m: mMusic)
			placeInAlbums(m, mAlbumsPlaced);
		mAlbumsPlaced = mFilms.size();
	}
	while(!mArrived.empty() && spent.elapsed() < AT_ONCE_MS)
	{
		const Found f = mArrived.back();
		mArrived.pop_back();
		const QString name = QString::fromUtf8(f.name.c_str()), h = QString::fromStdString(f.hash.toStdString());
		if((!SimpleMusic::isAudio(name) && !SimpleMusic::isArchive(name)) || mMusic.contains(h))
			continue;
		placeInAlbums(*mMusic.insert(h, { name, f.size, SimpleMusic::FileName(name), {} }), 0);
	}
	if(!mArrived.empty())
	{
		QTimer::singleShot(5, this, SLOT(showArrived()));
		return;
	}
	if(mPending == 0 && addUnknownAlbums())
	{
		lookForAlbums();
		return;
	}

	// One song that has the name of another is no album; and a compilation has the songs of the other albums: it is
	// there when files say its name.
	for(Film& f: mFilms)
		f.there = f.guessed || f.whole > 0 || (f.music.studio()? f.found.size() >= 2 : f.stated >= 2);
	showAlbums();
	fetchPosters();
}

// The albums that Wikipedia does not have, from the files that say them: "Artist - Album - 04 - Song".
bool SimpleSearchPage::addUnknownAlbums()
{
	struct Group { QString album, artist; std::map<int,QString> songs; };
	std::map<QString,Group> groups;
	for(const MusicFile& m: mMusic)
	{
		SimpleMusic::Said s;
		if(!m.albums.isEmpty() || !SimpleMusic::isAudio(m.name) || !SimpleMusic::said(m.name, s) || SimpleMusic::key(s.album).isEmpty())
			continue;
		Group& g = groups[SimpleMusic::key(s.album)];
		g.album = s.album;
		if(g.artist.isEmpty())
			g.artist = s.artist;
		g.songs.insert({ s.number, s.song });
	}

	static const size_t SONGS = 3;	// less is a file with a strange name
	bool added = false;
	for(const auto& i: groups)
	{
		const Group& g = i.second;
		if(g.songs.size() < SONGS || std::any_of(mFilms.begin(), mFilms.end(), [&i](const Film& f) { return f.music.titleKey == i.first; }))
			continue;
		Film f;
		f.series = f.album = f.asked = f.looked = f.guessed = true;
		f.en = f.music.title = g.album;
		f.music.artist = g.artist;
		for(const auto& s: g.songs)
			f.music.tracks << s.second;
		f.music.prepare();
		mFilms.push_back(f);
		added = true;
	}
	return added;
}

void SimpleSearchPage::showAlbums()
{
	// The studio albums first, then the live ones and the compilations. Those with half of their songs at least, then the ones
	// that the most files name: they are the albums people have, a box set has their songs too.
	std::vector<int> order;
	for(size_t i = 0; i < mFilms.size(); ++i)
		if(mFilms[i].there)
			order.push_back(int(i));
	auto rank = [this](int i)
	{
		const Film& f = mFilms[i];
		const bool half = f.whole > 0 || 2 * int(f.found.size()) >= f.music.tracks.size();
		return std::make_tuple(f.music.studio()? 0 : 1, half? 0 : 1, -(f.stated + 5 * f.whole), -int(f.found.size()));
	};
	std::stable_sort(order.begin(), order.end(), [&rank](int a, int b) { return rank(a) < rank(b); });

	const int scrolled = mGrid->verticalScrollBar()->value();
	mGrid->clear();
	for(const int i: order)
	{
		const Film& f = mFilms[i];
		const QString title = withoutBrackets(f.music.title), songs = f.found.empty()? tr("In one file") :
		        f.guessed? tr("%1 songs").arg(f.found.size()) : tr("%1 of %2 songs").arg(f.found.size()).arg(f.music.tracks.size());
		QListWidgetItem *it = new QListWidgetItem(QIcon(posterOfFilm(f)), title + (f.year.isEmpty()? QString() : " (" + f.year + ")") + "\n" + songs);
		it->setData(Qt::UserRole, i);
		it->setSizeHint(mGrid->gridSize());
		it->setToolTip(title + "\n" + f.music.artist);
		mGrid->addItem(it);
	}
	for(const SimpleNewsPage::Tile& t: mNews->tiles())
	{
		QListWidgetItem *it = new QListWidgetItem(QIcon(t.poster), t.title);
		it->setData(Qt::UserRole, -1);
		it->setData(Qt::UserRole + 1, t.post);
		it->setSizeHint(mGrid->gridSize());
		it->setToolTip(t.title);
		mGrid->addItem(it);
	}
	if(mFilm < 0)
		mInfo->setText(mGrid->count()? tr("Click an album to see its songs.") : tr("Searching..."));
	mGrid->verticalScrollBar()->setValue(scrolled);
}

void SimpleSearchPage::addAlbumFile(const Found& f)
{
	const QString name = QString::fromUtf8(f.name.c_str());
	if(!SimpleMusic::isAudio(name) && !SimpleMusic::isArchive(name))
		return;
	const SimpleMusic::Place place = SimpleMusic::FileName(name).placeIn(mFilms[mFilm].music, f.size);
	if(place.stated || place.track >= 0)
		addEpisodeFile(f, false);
	else
		mHidden.push_back(f);
}

/******************************************************************************/
/*                 Search: a film or a series, its seasons                    */
/******************************************************************************/

void SimpleSearchPage::clearDetails()
{
	++mDetailsCount;
	mTmdbId = 0;
	mSeasonInfo.clear();
	mShownSeasons.clear();
	mSeason = SEASON_OTHER;
	mSeasonChosen = false;
	mSeasonRunning.clear();
	mFactsText.clear();
	mSummaryText.clear();
	mSource.clear();
	mFacts->clear();
	mSummary->clear();
	mDetails->hide();
	mSeasonBar->hide();
	mGetSeason->hide();
	qDeleteAll(mSeasonButtons->findChildren<QPushButton*>());
	mEpisodes->clear();
}

// An episode has one row whatever its number of files; a file without episode number has its own.
static QString episodeKey(int episode, const QString& hash)
{
	return episode < 0? "z" + hash : QString("e%1").arg(episode, 4, 10, QChar('0'));	// sorted: the episodes first
}

void SimpleSearchPage::addEpisodeFile(const Found& f, bool other)
{
	const QString h = QString::fromStdString(f.hash.toStdString());
	auto known = mEpisodeFiles.find(h);
	if(known != mEpisodeFiles.end())
	{
		++known->sources[f.query];
		return;
	}
	const QString file = QString::fromUtf8(f.name.c_str());
	EpisodeFile e;
	e.hash = f.hash;
	e.name = QString::fromUtf8(f.name.c_str());
	e.size = f.size;
	e.season = SEASON_OTHER;
	e.episode = -1;
	e.sources[f.query] = 1;
	if(albumView())
	{
		if(!other)
			e.place = SimpleMusic::FileName(file).placeIn(mFilms[mFilm].music, f.size);
		if(e.place.whole)
			e.season = ALBUM_COPIES;
		else if(e.place.track >= 0)
		{
			e.season = 1;
			e.episode = e.place.track + 1;
		}
	}
	else if(!other && !episodeOf(e.name, e.season, e.episode))
	{
		QString plain = e.name;
		const int season = seasonOf(plain.replace('.', ' ').replace('_', ' '), QString());
		if(season > 0)
			e.season = season;	// a whole season in one file
	}
	mEpisodeFiles.insert(h, e);
	if(!albumView() || e.season != ALBUM_COPIES)	// those are in mCopies
		mBySeason[e.season][episodeKey(e.episode, h)] << h;
}

// How well a file suits someone who speaks this language, from what its name says: 3 in it, 2 with its subtitles,
// 1 not said, 0 in another one. Films and series without a word about it are in English, most of the time.
static int languageRank(const QString& file, const QString& lang)
{
	static const QRegularExpression french("^(french|truefrench|vf|vff|vfq|vfi|vf2|fr|fra|fre|multi|multilang)$"), subtitled("^(vostfr|vost|stfr|subfrench)$"),
	    english("^(en|eng|english|multi)$"),
	    other("^(deutsch|german|ger|deu|ita|italian|italiano|spanish|espanol|castellano|latino|esp|spa|rus|russian|pol|polish|lektor|hun|cze|dublado|legendado|swedish|nordic|dutch|turkish|hindi)$"),
	    cyrillic(QString::fromUtf8("[\u0400-\u04FF]"));
	int rank = cyrillic.match(file).hasMatch()? 0 : 1;
	for(const QString& w: plainWords(file))
	{
		const bool fr = french.match(w).hasMatch(), st = subtitled.match(w).hasMatch(), en = english.match(w).hasMatch();
		if(lang == "fr"? fr : en)
			return 3;
		if(lang == "fr" && st)
			rank = 2;
		else if(rank < 2 && (other.match(w).hasMatch() || (lang == "fr"? false : fr)))
			rank = 0;
	}
	return rank;
}

// The language first, then the most sources; among equals the largest under 4 GB, else the smallest.
QString SimpleSearchPage::bestFile(const QStringList& hashes) const
{
	for(const QString& h: hashes)
		if(mDownloads.count(RsFileHash(h.toStdString())))
			return h;	// the choice is made

	if(albumView())	// all of one same copy if possible: the one that has the most songs
	{
		static const uint64_t HUGE_SONG = 60ull << 20;	// studio masters: ten times larger for the same music
		QString best;
		for(const QString& h: hashes)
		{
			const EpisodeFile a = mEpisodeFiles.value(h), b = mEpisodeFiles.value(best);
			if(best.isEmpty() || ((a.size > HUGE_SONG) != (b.size > HUGE_SONG)? a.size <= HUGE_SONG : mCopySongs.value(h) != mCopySongs.value(best)? mCopySongs.value(h) > mCopySongs.value(best) : a.place.stated != b.place.stated? a.place.stated : a.count() != b.count()? a.count() > b.count() : a.size > b.size))
				best = h;
		}
		return best;
	}

	static const uint64_t LARGE = 4ull << 30;
	QString best;
	for(const QString& h: hashes)
	{
		if(best.isEmpty())
		{
			best = h;
			continue;
		}
		const EpisodeFile a = mEpisodeFiles.value(h), b = mEpisodeFiles.value(best);
		const int la = languageRank(a.name, infoLanguage()), lb = languageRank(b.name, infoLanguage());
		if(la != lb? la > lb : a.count() != b.count()? a.count() > b.count() :
		   (a.size < LARGE) != (b.size < LARGE)? a.size < LARGE : a.size < LARGE? a.size > b.size : a.size < b.size)
			best = h;
	}
	return best;
}

QStringList SimpleSearchPage::bestFilesOfSeason(uint64_t *size) const
{
	QStringList best;
	const auto season = mBySeason.find(mSeason);
	if(season != mBySeason.end())
		for(const auto& e: season->second)
			if(e.first.startsWith('e'))
			{
				best << bestFile(e.second);
				*size += mEpisodeFiles.value(best.last()).size;
			}
	return best;
}

QString SimpleSearchPage::seasonName(int season) const
{
	if(albumView())
		return season == ALBUM_COPIES? tr("Whole album") : season == 1? tr("Song by song") : tr("Other files");
	return season == SEASON_OTHER? tr("Other files") : season == 0? tr("Specials") : tr("Season %1").arg(season);
}

void SimpleSearchPage::showSeasons()
{
	QList<int> seasons;
	if(albumView())
	{
		std::vector<SimpleMusic::AlbumFile> files;
		for(auto f = mEpisodeFiles.constBegin(); f != mEpisodeFiles.constEnd(); ++f)
			files.push_back({ f.key(), f->name, f->size, f->count(), f->place });
		std::sort(files.begin(), files.end(), [](const SimpleMusic::AlbumFile& a, const SimpleMusic::AlbumFile& b) { return a.id < b.id; });	// the same order each time
		mCopies = SimpleMusic::copiesOf(mFilms[mFilm].music, files);
		mCopySongs.clear();
		for(const SimpleMusic::Copy& c: mCopies)
			for(const auto& song: c.songs)
				mCopySongs[song.second] = int(c.songs.size());
		if(!mCopies.empty())
			seasons << ALBUM_COPIES;
	}
	for(const auto& s: mBySeason)
		seasons << s.first;
	for(const auto& s: mSeasonInfo)
		if(!seasons.contains(s.first) && s.first > 0)
			seasons << s.first;
	std::sort(seasons.begin(), seasons.end());

	// The first season there is a file for, until the user chooses one.
	int season = mSeason;
	if(!mSeasonChosen)
	{
		season = SEASON_OTHER;
		for(const auto& s: mBySeason)
			if(s.first > 0 && s.first < season)
				season = s.first;
		if(season == SEASON_OTHER && mBySeason.count(0))
			season = 0;
		if((mBySeason.empty() || !mCopies.empty()) && !seasons.isEmpty())
			season = seasons.first();
	}
	if(season != mSeason)
	{
		mSeason = season;
		mEpisodes->clear();
	}

	if(seasons != mShownSeasons)
	{
		mShownSeasons = seasons;
		qDeleteAll(mSeasonButtons->findChildren<QPushButton*>());
		for(int s: seasons)
		{
			QPushButton *b = new QPushButton(seasonName(s));
			b->setCheckable(true);
			b->setProperty("season", s);
			b->setFocusPolicy(Qt::NoFocus);
			mSeasonButtons->layout()->addWidget(b);
			connect(b, &QPushButton::clicked, this, [this,s]()
			{
				mSeasonChosen = true;
				if(s != mSeason)
				{
					mSeason = s;
					mEpisodes->clear();
				}
				// Later: the buttons may be made again, this one included.
				QTimer::singleShot(0, this, [this]() { showSeasons(); showCount(); });
			});
		}
	}
	// Many seasons would leave no room for the episodes: the number alone then, but for the season shown.
	static const int NAMED_SEASONS = 6;
	for(QPushButton *b: mSeasonButtons->findChildren<QPushButton*>())
	{
		const int s = b->property("season").toInt();
		b->setChecked(s == mSeason);
		b->setVisible(!albumView() || seasons.size() > 1);
		if(s > 0 && s != SEASON_OTHER && !albumView() && seasons.size() > NAMED_SEASONS)
		{
			b->setText(s == mSeason? tr("Season %1").arg(s) : QString::number(s));
			b->setToolTip(tr("Season %1").arg(s));
			b->setStyleSheet("padding: 8px 11px;");
		}
	}
	mSeasonBar->setVisible(!seasons.isEmpty());

	if(mTmdbId && mSeason != SEASON_OTHER)
		askSeason(mSeason);
	showDetails();
	showEpisodes();
}

static void setRowFiles(QTreeWidgetItem *row, const QString& h)
{
	row->setData(EP_COL_NAME, ROLE_HASH, h);
	if(QWidget *w = row->treeWidget()? row->treeWidget()->itemWidget(row, EP_COL_GET) : nullptr)
		for(QPushButton *b: w->findChildren<QPushButton*>())
			if(b->property(BUTTON_HASH).isValid() && b->property(BUTTON_HASH).toString() != h)
			{
				b->setProperty(BUTTON_HASH, h);	// a better file came for this episode
				b->setProperty(BUTTON_STATE, 0);
			}
}

void SimpleSearchPage::fillEpisodeRow(QTreeWidgetItem *row, const EpisodeFile& f) const
{
	row->setText(EP_COL_FILE, f.name);
	row->setToolTip(EP_COL_FILE, f.name);
	row->setText(EP_COL_SIZE, misc::friendlyUnit(f.size));
	row->setText(EP_COL_SOURCES, QString::number(f.count()));
	const QString h = QString::fromStdString(f.hash.toStdString());
	setRowFiles(row, h);
	if(!row->data(EP_COL_GET, ROLE_EPISODE_FILES).toInt())
		row->setSizeHint(EP_COL_GET, QSize(210, 34));	// its buttons come when the row shows
}

// One row for the files that were made together, its songs under it.
void SimpleSearchPage::showAlbumCopies()
{
	QStringList before, now;
	for(int i = 0; i < mEpisodes->topLevelItemCount(); ++i)
		before << mEpisodes->topLevelItem(i)->data(EP_COL_NAME, ROLE_EPISODE_KEY).toString();
	for(const SimpleMusic::Copy& c: mCopies)
		now << c.id;
	if(before != now)
	{
		// Another order: made again, the open ones stay open.
		QSet<QString> open;
		for(int i = 0; i < mEpisodes->topLevelItemCount(); ++i)
			if(mEpisodes->topLevelItem(i)->isExpanded())
				open.insert(before[i]);
		const int scrolled = mEpisodes->verticalScrollBar()->value();
		mEpisodes->clear();
		for(const QString& id: now)
		{
			QTreeWidgetItem *row = new QTreeWidgetItem(mEpisodes);
			row->setData(EP_COL_NAME, ROLE_EPISODE_KEY, id);
			row->setSizeHint(EP_COL_GET, QSize(210, 34));
			row->setData(EP_COL_FILE, ROLE_EPISODE_KEY, open.contains(id));	// once it has its songs
		}
		mEpisodes->verticalScrollBar()->setValue(scrolled);
	}

	const QStringList& tracks = mFilms[mFilm].music.tracks;
	for(size_t i = 0; i < mCopies.size(); ++i)
	{
		const SimpleMusic::Copy& c = mCopies[i];
		QTreeWidgetItem *row = mEpisodes->topLevelItem(int(i));
		const QString suffix = QFileInfo(mEpisodeFiles.value(c.songs.empty()? c.file : c.songs.begin()->second).name).suffix().toUpper();
		row->setText(EP_COL_NAME, !c.songs.empty()? tr("%1 of %2 songs").arg(c.songs.size()).arg(tracks.size()) : c.archive? tr("Archive (%1)").arg(suffix) :
		                          c.disc? tr("Disc %1 in one file").arg(c.disc) : tr("One file"));
		const QString name = c.songs.empty()? c.name : (c.name.isEmpty()? mFilms[mFilm].music.title : c.name) + " - " + suffix;
		row->setText(EP_COL_FILE, name);
		row->setToolTip(EP_COL_FILE, name);
		row->setText(EP_COL_SIZE, misc::friendlyUnit(c.size));
		row->setText(EP_COL_SOURCES, QString::number(c.sources));

		QStringList hashes;
		int at = 0;
		for(const auto& song: c.songs)
		{
			hashes << song.second;
			if(at >= row->childCount())
				row->addChild(new QTreeWidgetItem);
			QTreeWidgetItem *child = row->child(at++);
			fillEpisodeRow(child, mEpisodeFiles.value(song.second));
			child->setText(EP_COL_NAME, mEpisodes->fontMetrics().elidedText(QString("%1. %2").arg(song.first + 1).arg(tracks[song.first]), Qt::ElideRight, 2 * LONGEST_SONG / 3));
		}
		while(row->childCount() > at)
			delete row->child(at);
		setRowFiles(row, c.songs.empty()? c.file : hashes.join(','));
		if(row->data(EP_COL_FILE, ROLE_EPISODE_KEY).toBool())
		{
			row->setData(EP_COL_FILE, ROLE_EPISODE_KEY, false);
			row->setExpanded(true);
		}
	}
	mGetSeason->hide();	// each row has its button
	mButtonsTimer->start();
}

// Brings the rows up to date without making them again: the selection and the open episodes stay.
void SimpleSearchPage::showEpisodes()
{
	if(albumView())
	{
		mEpisodes->headerItem()->setText(EP_COL_NAME, mSeason == ALBUM_COPIES? tr("Album") : tr("Song"));
		if(mSeason == ALBUM_COPIES)
		{
			showAlbumCopies();
			return;
		}
	}
	std::map<QString,QStringList> episodes;
	const auto found = mBySeason.find(mSeason);
	if(found != mBySeason.end())
		episodes = found->second;
	const auto info = mSeasonInfo.find(mSeason);
	if(info != mSeasonInfo.end())
		for(const auto& e: info->second.episodes)
			episodes[episodeKey(e.first, QString())];	// the ones nobody shares show too

	const bool other_season = mEpisodes->topLevelItemCount() == 0;
	int at = 0;
	for(const auto& e: episodes)
	{
		QTreeWidgetItem *row = mEpisodes->topLevelItem(at);
		if(!row || row->data(EP_COL_NAME, ROLE_EPISODE_KEY).toString() != e.first)
		{
			row = new QTreeWidgetItem;
			row->setData(EP_COL_NAME, ROLE_EPISODE_KEY, e.first);
			mEpisodes->insertTopLevelItem(at, row);
		}
		++at;

		if(e.first.startsWith('e'))
		{
			const int n = e.first.mid(1).toInt();
			QString name = albumView()? QString::number(n) : tr("Episode %1").arg(n);
			if(info != mSeasonInfo.end() && info->second.episodes.count(n))
			{
				const EpisodeInfo& i = info->second.episodes.at(n);
				if(!i.title.isEmpty())
					name += (albumView()? ". " : " - ") + i.title;
				// Plain text of a web site: never read as HTML.
				if(!i.date.isEmpty() || !i.summary.isEmpty())
					row->setToolTip(EP_COL_NAME, "<p>" + (i.date.isEmpty()? QString() : i.date.toHtmlEscaped() + "<br>") + i.summary.toHtmlEscaped() + "</p>");
			}
			row->setText(EP_COL_NAME, mEpisodes->fontMetrics().elidedText(name, Qt::ElideRight, LONGEST_SONG));
			if(row->text(EP_COL_NAME) != name && row->toolTip(EP_COL_NAME).isEmpty())
				row->setToolTip(EP_COL_NAME, name);
		}
		else
			row->setText(EP_COL_NAME, mSeason == SEASON_OTHER? tr("Other") : tr("Whole season or other"));

		if(e.second.isEmpty())
		{
			row->setText(EP_COL_FILE, tr("No file found"));
			row->setFlags(Qt::ItemIsEnabled);
			for(int col: { EP_COL_NAME, EP_COL_FILE })
				row->setForeground(col, QColor("#7B8494"));
			row->setSizeHint(EP_COL_GET, QSize(210, 34));
			continue;
		}
		if(!(row->flags() & Qt::ItemIsSelectable))
		{
			row->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable);
			for(int col: { EP_COL_NAME, EP_COL_FILE })
				row->setData(col, Qt::ForegroundRole, QVariant());
		}
		fillEpisodeRow(row, mEpisodeFiles.value(bestFile(e.second)));

		if(e.second.size() > 1)
		{
			QSet<QString> there;
			for(int i = 0; i < row->childCount(); ++i)
			{
				const QString h = row->child(i)->data(EP_COL_NAME, ROLE_HASH).toString();
				there.insert(h);
				fillEpisodeRow(row->child(i), mEpisodeFiles.value(h));
			}
			for(const QString& h: e.second)
				if(!there.contains(h))
				{
					QTreeWidgetItem *child = new QTreeWidgetItem;
					fillEpisodeRow(child, mEpisodeFiles.value(h));
					row->addChild(child);
				}
		}
	}

	if(other_season)
		mEpisodes->scrollToTop();

	uint64_t size = 0;
	const int n = bestFilesOfSeason(&size).size();
	if(mSeasonRunning.isEmpty())
		mGetSeason->setText((albumView()? tr("Download the album (%1 songs, %2)") : tr("Download the season (%1 episodes, %2)")).arg(n).arg(misc::friendlyUnit(size)));
	mGetSeason->setVisible(n > 1 && mSeason != SEASON_OTHER);
	mButtonsTimer->start();
}

// As showButtons(): the rows on screen only.
void SimpleSearchPage::showEpisodeButtons()
{
	const QRect view = mEpisodes->viewport()->rect();
	for(QTreeWidgetItem *it = mEpisodes->itemAt(view.topLeft() + QPoint(1, 1));
	    it && mEpisodes->visualItemRect(it).top() < view.bottom(); it = mEpisodes->itemBelow(it))
	{
		const int files = it->childCount() + 1;
		if(!(it->flags() & Qt::ItemIsSelectable) || it->data(EP_COL_GET, ROLE_EPISODE_FILES).toInt() == files)
			continue;
		it->setData(EP_COL_GET, ROLE_EPISODE_FILES, files);
		QList<QPushButton*> buttons = { downloadButton(it, mGet, mInfo, it->data(EP_COL_NAME, ROLE_HASH).toString()) };
		if(files > 1)
		{
			const bool copy = albumView() && mSeason == ALBUM_COPIES;
			QPushButton *choose = new QPushButton((copy? tr("Songs (%1)") : tr("Choose (%1)")).arg(files - 1));
			choose->setObjectName("row");
			choose->setFocusPolicy(Qt::NoFocus);
			choose->setToolTip(copy? tr("Show the songs of this copy") : albumView()? tr("Show all the files of this song") : tr("Show all the files of this episode"));
			connect(choose, &QPushButton::clicked, this, [this,it]()
			{
				mSeasonChosen = true;
				it->setExpanded(!it->isExpanded());
			});
			buttons << choose;
		}
		setRowButtons(it, EP_COL_GET, buttons);
	}
	showStates();
}

void SimpleSearchPage::requestEpisodes(const QStringList& hashes)
{
	int added = 0;
	QStringList wanted = hashes;
	wanted.removeDuplicates();	// an episode and its best file, both selected
	for(const QString& h: wanted)
		if(mEpisodeFiles.contains(h))
		{
			const EpisodeFile f = mEpisodeFiles.value(h);
			added += request(f.name, f.hash, f.size);
		}
	mInfo->setText(added == wanted.size()? (added == 1? tr("1 file added to your downloads.") : tr("%1 files added to your downloads.").arg(added))
	                                     : tr("%1 files added to your downloads, you already had the %2 others.").arg(added).arg(wanted.size() - added));
}

void SimpleSearchPage::downloadSeason()
{
	uint64_t size = 0;
	if(mSeasonRunning.isEmpty())
		requestEpisodes(bestFilesOfSeason(&size));
	else if(cancelDownloads(this, mSeasonRunning))
		mInfo->setText(albumView()? tr("The album is cancelled.") : tr("The season is cancelled."));
	showStates();
}

/* ---- What is known of the film or the series: TMDB with a key, else Wikipedia and Wikidata. All through Tor. ---- */

void SimpleSearchPage::askDetails()
{
	const Film& f = mFilms[mFilm];
	const QString lang = infoLanguage();
	mSummary->setPlainText(tr("Looking for a summary..."));
	if(f.album)
	{
		QStringList facts;
		for(const QString& t: { f.music.artist, f.year, f.music.tracks.isEmpty()? QString() : tr("%1 songs").arg(f.music.tracks.size()) })
			if(!t.isEmpty())
				facts << t;
		mFactsText = facts.join(QString::fromUtf8("  \u00B7  "));
		if(f.guessed)
			mSummaryText = tr("An album found by the names of its files.");
		showDetails();
		if(!f.guessed)
			askWikipedia(lang);
		return;
	}

	QStringList titles;
	for(const QString& t: { lang == "fr"? f.fr : f.en, f.en, f.fr })
		if(!t.isEmpty() && !titles.contains(withoutBrackets(t)))
			titles << withoutBrackets(t);
	if(!tmdbKey().isEmpty())
		askTmdb(titles);
	else
		askWikipedia(lang);
}

void SimpleSearchPage::askWikipedia(const QString& wanted)
{
	const Film& f = mFilms[mFilm];
	const QString lang = (wanted == "fr"? f.fr : f.en).isEmpty()? (wanted == "fr"? "en" : "fr") : wanted;
	const QString title = lang == "fr"? f.fr : f.en;
	QUrl url(QString("https://%1.wikipedia.org/w/api.php").arg(lang));
	QUrlQuery q;
	for(const auto& i: std::vector<std::pair<QString,QString>>{ { "action", "query" }, { "format", "json" }, { "redirects", "1" },
	        { "prop", "extracts|pageprops" }, { "exintro", "1" }, { "explaintext", "1" }, { "ppprop", "wikibase_item" }, { "titles", title } })
		q.addQueryItem(i.first, QString::fromLatin1(QUrl::toPercentEncoding(i.second)));
	url.setQuery(q);

	const uint32_t id = mDetailsCount;
	torGetKept(url, "wikipedia " + lang + " " + title, this, [this,id,wanted](const QByteArray& data)
	{
		if(id != mDetailsCount)
			return;
		const QJsonObject pages = QJsonDocument::fromJson(data).object()["query"].toObject()["pages"].toObject();
		const QJsonObject page = pages.isEmpty()? QJsonObject() : pages.begin().value().toObject();
		mSummaryText = page["extract"].toString().trimmed();
		mSource = "Wikipedia";
		if(mSummaryText.isEmpty())
			mSummaryText = data.isEmpty() && !SimpleUi::trial()? tr("No summary: Wikipedia does not answer.") : tr("No summary found.");
		showDetails();
		const QString item = page["pageprops"].toObject()["wikibase_item"].toString();
		if(!item.isEmpty() && !albumView())
			askWikidata(item, wanted);
	});
}

static QStringList wikidataItems(const QJsonObject& claims, const QString& property, int most)
{
	QStringList ids;
	for(const QJsonValue& v: claims[property].toArray())
	{
		const QString id = v.toObject()["mainsnak"].toObject()["datavalue"].toObject()["value"].toObject()["id"].toString();
		if(!id.isEmpty() && ids.size() < most)
			ids << id;
	}
	return ids;
}

static QString wikidataValue(const QJsonObject& claims, const QString& property, const QString& field)
{
	const QJsonArray a = claims[property].toArray();
	return a.isEmpty()? QString() : a.first().toObject()["mainsnak"].toObject()["datavalue"].toObject()["value"].toObject()[field].toString().remove('+');
}

// The facts are items of their own on Wikidata: a second question gives their names.
void SimpleSearchPage::askWikidata(const QString& item, const QString& lang)
{
	const uint32_t id = mDetailsCount;
	torGetKept(QUrl("https://www.wikidata.org/w/api.php?action=wbgetentities&format=json&props=claims&ids=" + item), "wikidata " + item, this,
	           [this,id,item,lang](const QByteArray& data)
	{
		if(id != mDetailsCount)
			return;
		const QJsonObject claims = QJsonDocument::fromJson(data).object()["entities"].toObject()[item].toObject()["claims"].toObject();
		const bool series = seriesView();
		const QStringList genres = wikidataItems(claims, "P136", 3), actors = wikidataItems(claims, "P161", 6),
		                  makers = wikidataItems(claims, series? "P170" : "P57", 2);	// creators of a series, directors of a film
		QStringList numbers;
		if(series)
		{
			const QString first = wikidataValue(claims, "P580", "time").left(4), last = wikidataValue(claims, "P582", "time").left(4);
			if(!first.isEmpty())
				numbers << (last.isEmpty() || last == first? first : first + "-" + last);
			const int seasons = wikidataValue(claims, "P2437", "amount").toInt(), episodes = wikidataValue(claims, "P1113", "amount").toInt();
			if(seasons)
				numbers << (seasons == 1? tr("1 season") : tr("%1 seasons").arg(seasons));
			if(episodes)
				numbers << tr("%1 episodes").arg(episodes);
		}
		else
		{
			const QString minutes = wikidataValue(claims, "P2047", "amount"), unit = wikidataValue(claims, "P2047", "unit");
			if(!mFilms[mFilm].year.isEmpty())
				numbers << mFilms[mFilm].year;
			if(!minutes.isEmpty() && unit.endsWith("/Q7727"))	// in minutes
				numbers << tr("%1 min").arg(qRound(minutes.toDouble()));
		}
		mFactsText = numbers.join(QString::fromUtf8("  \u00B7  "));
		showDetails();

		const QStringList all = genres + makers + actors;
		if(all.isEmpty())
			return;
		torGetKept(QUrl("https://www.wikidata.org/w/api.php?action=wbgetentities&format=json&props=labels&languages=" + lang + "|en|mul&ids=" + all.join('|')),
		           "wikidata names " + lang + " " + all.join(' '), this, [this,id,lang,series,numbers,genres,makers,actors](const QByteArray& data)
		{
			if(id != mDetailsCount)
				return;
			const QJsonObject items = QJsonDocument::fromJson(data).object()["entities"].toObject();
			// "crime television series", "film dramatique": it is known to be a film or a series.
			static const QRegularExpression kind(QString::fromUtf8("(^|\\s)(television series|television program|film|série télévisée|série|de télévision)(?=\\s|$)"),
			                                     QRegularExpression::CaseInsensitiveOption);
			auto names = [&items,&lang](const QStringList& ids)
			{
				QStringList l;
				for(const QString& i: ids)
				{
					const QJsonObject labels = items[i].toObject()["labels"].toObject();
					for(const QString& in: { lang, QString("en"), QString("mul") })
						if(labels.contains(in))
						{
							l << labels[in].toObject()["value"].toString();
							break;
						}
				}
				return l.join(", ");
			};
			QStringList first = numbers;
			const QString what = names(genres).split(", ").replaceInStrings(kind, " ").join(", ").simplified().replace(" ,", ",");
			if(!what.isEmpty() && !what.startsWith(','))
				first << what;
			QStringList lines = { first.join(QString::fromUtf8("  \u00B7  ")) };
			if(!makers.isEmpty())
				lines << (series? tr("Created by %1") : tr("Directed by %1")).arg(names(makers));
			if(!actors.isEmpty())
				lines << tr("With %1").arg(names(actors));
			mFactsText = lines.join('\n');
			showDetails();
		});
	});
}

// Asks each title in turn until one gives the film or the series, then all about it. Wikipedia when none does.
void SimpleSearchPage::askTmdb(const QStringList& titles)
{
	const QString lang = infoLanguage();
	if(titles.isEmpty())
	{
		askWikipedia(lang);
		return;
	}
	const bool tv = seriesView();
	const uint32_t id = mDetailsCount;
	const QString title = titles.first();
	torGetKept(tmdbUrl(tv? "search/tv" : "search/movie", { { "query", title }, { "language", lang }, { "include_adult", "true" } }),
	           QString("tmdb search ") + (tv? "series" : "films") + " " + lang + " " + title, this, [this,id,tv,lang,titles](const QByteArray& data)
	{
		if(id != mDetailsCount)
			return;
		const Film& f = mFilms[mFilm];
		int found = 0;
		for(const QJsonValue& v: QJsonDocument::fromJson(data).object()["results"].toArray())
		{
			const QJsonObject r = v.toObject();
			bool same = false;
			for(const QString& t: { r[tv? "name" : "title"].toString(), r[tv? "original_name" : "original_title"].toString() })
				same = same || (!f.en.isEmpty() && sameTitle(withoutBrackets(f.en), t)) || (!f.fr.isEmpty() && sameTitle(withoutBrackets(f.fr), t));
			const int year = r[tv? "first_air_date" : "release_date"].toString().left(4).toInt();
			if(!same || (year && !f.year.isEmpty() && qAbs(year - f.year.toInt()) > 1))
				continue;
			found = r["id"].toInt();
			break;
		}
		if(!found)
		{
			askTmdb(titles.mid(1));
			return;
		}
		torGetKept(tmdbUrl(QString(tv? "tv/%1" : "movie/%1").arg(found), { { "language", lang }, { "append_to_response", "credits,translations" } }),
		           QString("tmdb %1 %2 %3").arg(QString(tv? "series" : "films"), lang).arg(found), this, [this,id,lang](const QByteArray& data)
		{
			if(id != mDetailsCount)
				return;
			const QJsonObject about = QJsonDocument::fromJson(data).object();
			if(about.isEmpty())
				askWikipedia(lang);
			else
				showTmdb(about);
		});
	});
}

void SimpleSearchPage::showTmdb(const QJsonObject& about)
{
	const bool tv = seriesView();
	QStringList first;
	if(about["vote_count"].toInt() > 0)
		first << QString::fromUtf8("\u2605 %1/10").arg(about["vote_average"].toDouble(), 0, 'f', 1);
	const QString begin = about[tv? "first_air_date" : "release_date"].toString().left(4), end = about["last_air_date"].toString().left(4);
	if(!begin.isEmpty())
		first << (tv && about["status"].toString() == "Ended" && !end.isEmpty() && end != begin? begin + "-" + end : begin);
	if(tv)
	{
		const int seasons = about["number_of_seasons"].toInt();
		first << (seasons == 1? tr("1 season") : tr("%1 seasons").arg(seasons)) << tr("%1 episodes").arg(about["number_of_episodes"].toInt());
	}
	else if(about["runtime"].toInt())
		first << tr("%1 min").arg(about["runtime"].toInt());

	auto names = [](const QJsonArray& a, int most, const QString& job = QString())
	{
		QStringList l;
		for(const QJsonValue& v: a)
			if(l.size() < most && (job.isEmpty() || v.toObject()["job"].toString() == job))
				l << v.toObject()["name"].toString();
		return l.join(", ");
	};
	const QString genres = names(about["genres"].toArray(), 3);
	if(!genres.isEmpty())
		first << genres;
	const QJsonObject credits = about["credits"].toObject();
	const QString makers = tv? names(about["created_by"].toArray(), 2) : names(credits["crew"].toArray(), 2, "Director");
	const QString actors = names(credits["cast"].toArray(), 6);
	QStringList lines = { first.join(QString::fromUtf8("  \u00B7  ")) };
	if(!makers.isEmpty())
		lines << (tv? tr("Created by %1") : tr("Directed by %1")).arg(makers);
	if(!actors.isEmpty())
		lines << tr("With %1").arg(actors);
	mFactsText = lines.join('\n');

	mSource = "TMDB";
	mSummaryText = about["overview"].toString();
	if(mSummaryText.isEmpty())	// not translated: in English
		for(const QJsonValue& v: about["translations"].toObject()["translations"].toArray())
			if(v.toObject()["iso_639_1"].toString() == "en")
				mSummaryText = v.toObject()["data"].toObject()["overview"].toString();
	if(mSummaryText.isEmpty())
		mSummaryText = tr("No summary found.");

	// A film without a poster so far, or with a title logo.
	const QString poster = about["poster_path"].toString();
	Film& f = mFilms[mFilm];
	if(!poster.isEmpty() && f.data.isEmpty())
	{
		f.picture = "https://image.tmdb.org/t/p/w185" + poster;
		f.wide = false;
		fetchPosters();
	}
	if(tv)
	{
		mTmdbId = about["id"].toInt();
		for(const QJsonValue& v: about["seasons"].toArray())
		{
			SeasonInfo& s = mSeasonInfo[v.toObject()["season_number"].toInt()];
			s.poster = v.toObject()["poster_path"].toString();
			s.summary = v.toObject()["overview"].toString();
		}
		showSeasons();
	}
	else
		showDetails();
}

void SimpleSearchPage::askSeason(int season)
{
	SeasonInfo& s = mSeasonInfo[season];
	if(s.asked)
		return;
	s.asked = true;
	const uint32_t id = mDetailsCount;
	const QString lang = infoLanguage();
	torGetKept(tmdbUrl(QString("tv/%1/season/%2").arg(mTmdbId).arg(season), { { "language", lang } }),
	           QString("tmdb season %1 %2 %3").arg(lang).arg(mTmdbId).arg(season), this, [this,id,season](const QByteArray& data)
	{
		if(id != mDetailsCount)
			return;
		for(const QJsonValue& v: QJsonDocument::fromJson(data).object()["episodes"].toArray())
		{
			const QJsonObject e = v.toObject();
			mSeasonInfo[season].episodes[e["episode_number"].toInt()] = { e["name"].toString(), e["overview"].toString(), e["air_date"].toString() };
		}
		if(season == mSeason)
			showEpisodes();
	});
	if(!s.poster.isEmpty())
	{
		const QString path = s.poster;
		torGetKept(QUrl("https://image.tmdb.org/t/p/w185" + path), "tmdb picture " + path, this, [this,id,season,path](const QByteArray& data)
		{
			QPixmap p;
			if(id == mDetailsCount && season == mSeason && p.loadFromData(data))
			{
				rememberSource(data, "https://image.tmdb.org/t/p/w185" + path);
				setPoster(mFilmPoster, p.scaled(DETAILS_POSTER_SIZE, Qt::KeepAspectRatio, Qt::SmoothTransformation), data);
			}
			if(id == mDetailsCount && season != mSeason)
				mSeasonInfo[season].asked = false;	// shown when the user comes back to it: it is kept by now
		});
	}
}

void SimpleSearchPage::showDetails()
{
	mFacts->setText(mFactsText);
	mFacts->setVisible(!mFactsText.isEmpty());
	QString text = mSummaryText;
	const auto season = mSeasonInfo.find(mSeason);
	if(season != mSeasonInfo.end() && !season->second.summary.isEmpty())
		text = tr("Season %1: %2").arg(mSeason).arg(season->second.summary) + "\n\n" + text;
	if(!text.isEmpty() && !mSource.isEmpty())
		text += "\n(" + mSource + ")";
	if(!text.isEmpty() && text != mSummary->toPlainText())
		mSummary->setPlainText(text);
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
	if(found->second.size() == 1)
	{
		openPost(*found->second.begin());	// nothing to choose before its episodes
		return;
	}
	std::vector<std::pair<int,int>> rows;	// first season, post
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
	l->addWidget(makeHint(tr("Click a season to see its episodes and choose what to download.")));

	QTreeWidget *list = new QTreeWidget;
	list->setHeaderLabels({ tr("Season"), tr("Post"), tr("Channel"), tr("Date") });
	list->setRootIsDecorated(false);
	list->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	list->header()->setSectionResizeMode(1, QHeaderView::Stretch);
	for(const auto& r: rows)
	{
		const Post& p = mPosts[r.second];
		QTreeWidgetItem *it = new QTreeWidgetItem;
		const std::set<int> seasons = seasonsOfFiles(p.fileNames);
		it->setText(0, seasons.size() > 1? seasonsText(seasons) : r.first? tr("Season %1").arg(r.first) : tr("-"));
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

	connect(list, &QTreeWidget::itemClicked, &d, [this](QTreeWidgetItem *it, int) { openPost(it->data(0, Qt::UserRole).toInt()); });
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
	d.resize(820, 620);
	QVBoxLayout *l = new QVBoxLayout(&d);

	QHBoxLayout *top = new QHBoxLayout;
	QLabel *poster = new QLabel;
	setPoster(poster, posterOf(p), p.thumbnail);
	const QByteArray thumbnail = p.thumbnail;
	enlargeOnClick(poster, false, [thumbnail](const QPoint&) { return ShownPicture{ thumbnail, QString(), QString() }; });
	top->addWidget(poster);
	QVBoxLayout *right = new QVBoxLayout;
	right->addWidget(makeTitle(p.title));
	// The channel leads to its line in the settings, where it is followed or not.
	const QString channel_id = p.channelId;
	auto show_channel = [this,&d](const QString& id)
	{
		d.accept();
		QMetaObject::invokeMethod(window(), "showChannel", Qt::QueuedConnection, Q_ARG(QString, id));
	};
	QLabel *from = makeHint("<a href=\"channel\" style=\"color: #FF9F43;\">" + p.channel.toHtmlEscaped() + "</a> - "
	                        + QDateTime::fromSecsSinceEpoch(p.publishTs).toString(Qt::TextDate).toHtmlEscaped());
	from->setTextFormat(Qt::RichText);
	from->setToolTip(tr("Show this channel in the settings"));
	connect(from, &QLabel::linkActivated, &d, [show_channel,channel_id](const QString&) { show_channel(channel_id); });
	right->addWidget(from);
	QTextBrowser *text = new QTextBrowser;
	// The colours of a post are for a white page: blue links do not show on this dark one.
	QString html = p.text;
	html.remove(QRegularExpression("(?<=[\"';\\s])(background-)?color\\s*:\\s*[^;\"']+;?", QRegularExpression::CaseInsensitiveOption));
	html.remove(QRegularExpression("\\s(bg)?color\\s*=\\s*(\"[^\"]*\"|'[^']*')", QRegularExpression::CaseInsensitiveOption));
	// Its files are listed below: their links go. The one of a channel leads to the settings, the others are plain text.
	static const QRegularExpression link("<a\\b[^>]*?href\\s*=\\s*(\"[^\"]*\"|'[^']*')[^>]*>(.*?)</a>",
	                                     QRegularExpression::CaseInsensitiveOption | QRegularExpression::DotMatchesEverythingOption);
	int at = 0;
	for(QRegularExpressionMatch m = link.match(html, at); m.hasMatch(); m = link.match(html, at))
	{
		const RetroShareLink to(m.captured(1).mid(1, m.captured(1).length() - 2).replace("&amp;", "&"));
		QString in = m.captured(2);
		if(to.valid() && (to.type() == RetroShareLink::TYPE_FILE || to.type() == RetroShareLink::TYPE_EXTRAFILE || to.type() == RetroShareLink::TYPE_FILE_TREE))
			in.clear();
		else if(to.valid() && to.type() == RetroShareLink::TYPE_CHANNEL)
			in = "<a href=\"" + to.id().toHtmlEscaped() + "\">" + in + "</a>";
		else
			in.remove(QRegularExpression("text-decoration\\s*:[^;\"']*;?|</?u>", QRegularExpression::CaseInsensitiveOption));	// not underlined like a link
		html.replace(m.capturedStart(), m.capturedLength(), in);
		at = m.capturedStart() + in.length();
	}
	html.remove(QRegularExpression("<p\\b[^>]*>(\\s|&nbsp;|<br[^>]*>|</?span[^>]*>)*</p>", QRegularExpression::CaseInsensitiveOption));	// the lines of the links
	html.replace(QRegularExpression("(^|<body[^>]*>|<p\\b[^>]*>)(\\s|&nbsp;|<br[^>]*>)+", QRegularExpression::CaseInsensitiveOption), "\\1");
	text->document()->setDefaultStyleSheet("a { color: #FF9F43; }");
	text->setOpenLinks(false);
	connect(text, &QTextBrowser::anchorClicked, &d, [show_channel](const QUrl& u) { show_channel(u.toString()); });
	text->setHtml(html);
	right->addWidget(text, 1);
	top->addLayout(right, 1);
	l->addLayout(top, 1);

	// The episodes in their order, then the other files by name.
	struct Row { SimplePostFile file; QString name; bool numbered; int season; int episode; };
	std::vector<Row> rows;
	uint64_t total = 0;
	bool series = false;
	for(const SimplePostFile& f: filesOfPost(p))
	{
		Row r = { f, QString::fromUtf8(f.name.c_str()), false, 0, 0 };
		r.numbered = episodeOf(r.name, r.season, r.episode);
		series = series || r.numbered;
		total += f.size;
		rows.push_back(r);
	}
	QCollator byName;
	byName.setNumericMode(true);
	byName.setCaseSensitivity(Qt::CaseInsensitive);
	std::stable_sort(rows.begin(), rows.end(), [&byName](const Row& a, const Row& b)
	{
		if(a.numbered != b.numbered)
			return a.numbered;
		if(a.season != b.season)
			return a.season < b.season;
		if(a.episode != b.episode)
			return a.episode < b.episode;
		return byName.compare(a.name, b.name) < 0;
	});

	enum { COL_EPISODE = 0, COL_FILE = 1, COL_SIZE = 2, COL_STATE = 3, COL_GET = 4 };
	QTreeWidget *files = new QTreeWidget;
	files->setHeaderLabels({ tr("Episode"), tr("Name"), tr("Size"), QString(), QString() });
	files->setRootIsDecorated(false);
	files->setSelectionMode(QAbstractItemView::ExtendedSelection);
	files->header()->setStretchLastSection(false);
	files->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
	files->header()->setSectionResizeMode(COL_FILE, QHeaderView::Stretch);
	files->setColumnHidden(COL_EPISODE, !series);
	files->header()->moveSection(COL_GET, 0);	// beside the name
	for(size_t n = 0; n < rows.size(); ++n)
	{
		const Row& r = rows[n];
		QTreeWidgetItem *it = new QTreeWidgetItem;
		if(r.numbered)
			it->setText(COL_EPISODE, tr("Season %1, episode %2").arg(r.season).arg(r.episode));
		it->setText(COL_FILE, r.name);
		it->setToolTip(COL_FILE, r.file.folder.empty()? r.name : QString::fromUtf8(r.file.folder.c_str()) + "/" + r.name);
		it->setText(COL_SIZE, misc::friendlyUnit(r.file.size));
		it->setData(COL_EPISODE, Qt::UserRole, int(n));
		files->addTopLevelItem(it);
	}
	const bool several = rows.size() > 1;
	if(several)
		l->addWidget(files, 2);
	else
	{
		files->setMaximumHeight(96);
		l->addWidget(files);
	}

	QHBoxLayout *buttons = new QHBoxLayout;
	QLabel *state = makeHint(rows.empty()? tr("No file in this post.") :
	                         several? tr("Ctrl or Shift + click to choose several files.") : QString());
	QPushButton *all = new QPushButton(tr("Download all (%1 files, %2)").arg(rows.size()).arg(misc::friendlyUnit(total)));
	all->setVisible(several);
	QPushButton *dl = new QPushButton(tr("Download"));
	dl->setObjectName("primary");
	dl->setEnabled(false);
	dl->hide();	// each row has its button: this one is for several rows
	QPushButton *close = new QPushButton(tr("Close"));
	buttons->addWidget(state, 1);
	buttons->addWidget(all);
	buttons->addWidget(dl);
	buttons->addWidget(close);
	l->addLayout(buttons);

	const QByteArray picture = p.thumbnail;
	auto get = [rows,state,picture](const QList<QTreeWidgetItem*>& wanted)
	{
		int added = 0;
		const std::string base = rsFiles? rsFiles->getDownloadDirectory() : std::string();
		for(QTreeWidgetItem *it: wanted)
		{
			const SimplePostFile& f = rows[it->data(COL_EPISODE, Qt::UserRole).toInt()].file;
			// The files of a collection go in its own folder, as in the classic interface.
			const std::string dest = f.folder.empty()? std::string() : base + "/" + f.folder;
			if(rsFiles && requestStreaming(f.name, f.hash, f.size, dest))
			{
				keepDownloadPoster(f.hash, picture, it->text(COL_FILE));
				it->setText(COL_STATE, QString());	// its button says it
				++added;
			}
			else if(it->text(COL_STATE).isEmpty())
				it->setText(COL_STATE, SimpleNewsPage::tr("Already there"));
		}
		state->setText(added == 1? SimpleNewsPage::tr("1 file added to your downloads.")
		                         : SimpleNewsPage::tr("%1 files added to your downloads.").arg(added));
	};
	connect(files, &QTreeWidget::itemSelectionChanged, &d, [files,dl]()
	{
		const int n = files->selectedItems().size();
		dl->setEnabled(n > 0);
		dl->setVisible(n > 1);
		dl->setText(n > 1? SimpleNewsPage::tr("Download %1 files").arg(n) : SimpleNewsPage::tr("Download"));
	});
	connect(files, &QTreeWidget::itemDoubleClicked, &d, [get](QTreeWidgetItem *it, int) { get({ it }); });
	connect(dl, &QPushButton::clicked, &d, [get,files]() { get(files->selectedItems()); });
	connect(all, &QPushButton::clicked, &d, [get,files,all]()
	{
		QList<QTreeWidgetItem*> every;
		for(int n = 0; n < files->topLevelItemCount(); ++n)
			every << files->topLevelItem(n);
		get(every);
		all->setEnabled(false);
		all->setText(SimpleNewsPage::tr("Downloading"));
		showDownloadStates(files, downloadsNow());
	});
	for(int n = 0; n < files->topLevelItemCount(); ++n)
		setRowButtons(files->topLevelItem(n), COL_GET, { downloadButton(files->topLevelItem(n), dl, state,
		                      QString::fromStdString(rows[n].file.hash.toStdString())) });
	addMenu(files, { dl });
	if(rows.size() == 1)
		files->topLevelItem(0)->setSelected(true);
	showDownloadStates(files, downloadsNow());
	QTimer states;
	connect(&states, &QTimer::timeout, files, [files]() { showDownloadStates(files, downloadsNow()); });
	states.start(2000);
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
	l->setContentsMargins(0, 0, 0, 0);
	mInfo = makeHint(tr("Channels are kept by contributors who post new releases. Follow one: its posts show in Search."));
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
	mList->header()->setResizeContentsPrecision(0);	// hundreds of rows: measure the ones on screen only
	// Click a column title to sort by it; the order is kept.
	mList->setSortingEnabled(true);
	mList->sortByColumn(Settings->valueFromGroup("SimpleUi", "ChannelSortColumn", 0).toInt(),
	                    Qt::SortOrder(Settings->valueFromGroup("SimpleUi", "ChannelSortOrder", int(Qt::DescendingOrder)).toInt()));
	connect(mList->header(), SIGNAL(sortIndicatorChanged(int,Qt::SortOrder)), this, SLOT(sortChanged(int,Qt::SortOrder)));
	l->addWidget(mList, 1);

	QHBoxLayout *buttons = new QHBoxLayout;
	mCategory = makeCombo();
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

	addMenu(mList, { mFollow }, [this](QMenu& menu)
	{
		QMenu *categories = menu.addMenu(tr("Category"));
		for(int i = 0; i < mCategory->count(); ++i)
		{
			QAction *a = categories->addAction(mCategory->itemText(i));
			a->setCheckable(true);
			a->setChecked(i == mCategory->currentIndex());
			connect(a, &QAction::triggered, this, [this,i]() { mCategory->setCurrentIndex(i); categoryChanged(i); });
		}
	});
	connect(mFollow, SIGNAL(clicked()), this, SLOT(toggleFollow()));
	connect(mCategory, SIGNAL(activated(int)), this, SLOT(categoryChanged(int)));
	connect(mList, SIGNAL(itemSelectionChanged()), this, SLOT(selectionChanged()));
	connect(mList, SIGNAL(itemDoubleClicked(QTreeWidgetItem*,int)), this, SLOT(toggleFollow()));

	mTimer = new QTimer(this);
	connect(mTimer, SIGNAL(timeout()), this, SLOT(refresh()));
	mTimer->start(30000);

	mButtonsTimer = new QTimer(this);
	mButtonsTimer->setSingleShot(true);
	mButtonsTimer->setInterval(30);
	connect(mButtonsTimer, SIGNAL(timeout()), this, SLOT(showButtons()));
	connect(mList->verticalScrollBar(), SIGNAL(valueChanged(int)), mButtonsTimer, SLOT(start()));
	connect(mList->header(), SIGNAL(sortIndicatorChanged(int,Qt::SortOrder)), mButtonsTimer, SLOT(start()));
	mList->viewport()->installEventFilter(this);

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

bool SimpleChannelsPage::eventFilter(QObject *object, QEvent *event)
{
	if(object == mList->viewport() && (event->type() == QEvent::Resize || event->type() == QEvent::Show))
		mButtonsTimer->start();
	return QWidget::eventFilter(object, event);
}

// The Follow buttons of the rows on screen: a widget in each of hundreds of rows blocks the window for seconds.
void SimpleChannelsPage::showButtons()
{
	const QRect view = mList->viewport()->rect();
	for(QTreeWidgetItem *it = mList->itemAt(view.topLeft() + QPoint(1, 1));
	    it && mList->visualItemRect(it).top() < view.bottom(); it = mList->itemBelow(it))
		if(!mList->itemWidget(it, 0))
		{
			const bool f = it->data(0, ROLE_FOLLOWED).toBool();
			QPushButton *follow = rowButton(it, mFollow, f? QString::fromUtf8("\u2713 ") + tr("Followed") : tr("Follow"));
			follow->setToolTip(f? tr("Stop following") : tr("Its posts show in Search"));
			setRowButtons(it, 0, { follow });
		}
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

void SimpleChannelsPage::showChannel(const QString& id)
{
	mWanted = id;
	if(!mChannels.empty())
		fill();
}

void SimpleChannelsPage::fill()
{
	const QString selected = !mWanted.isEmpty()? mWanted : mList->currentItem()? mList->currentItem()->data(0, ROLE_CHANNEL_ID).toString() : QString();
	int followed = 0;

	const int scrolled = mList->verticalScrollBar()->value();
	mList->setSortingEnabled(false);
	mList->clear();

	QList<QTreeWidgetItem*> rows;	// added in one go: one by one, each lays the whole list out again
	QTreeWidgetItem *current = nullptr;
	for(const RsGroupMetaData& g: mChannels)
	{
		const bool f = IS_GROUP_SUBSCRIBED(g.mSubscribeFlags);
		followed += f? 1 : 0;

		const QString id = QString::fromStdString(g.mGroupId.toStdString());
		const QString name = QString::fromUtf8(g.mGroupName.c_str());
		const QString category = categoryName(channelCategory(id, name));

		SimpleChannelItem *it = new SimpleChannelItem;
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
		it->setSizeHint(0, QSize(110, 34));	// its button comes when the row shows
		rows << it;
		if(id == selected)
			current = it;
	}
	mList->addTopLevelItems(rows);
	if(current)
		mList->setCurrentItem(current);
	mList->setSortingEnabled(true);
	// The list stays where it was, to follow several channels in a row.
	mList->doItemsLayout();
	mList->verticalScrollBar()->setValue(scrolled);
	if(!mWanted.isEmpty() && !mChannels.empty())
	{
		if(mList->currentItem())
			mList->scrollToItem(mList->currentItem(), QAbstractItemView::PositionAtCenter);
		mWanted.clear();
	}
	showButtons();

	mInfo->setText(mChannels.empty()?
	                   tr("No channel yet: channels come through your friends, wait a few minutes.") :
	                   tr("%1 channels known, %2 followed. Press Follow: its posts show in Search. "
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
		if(follow)
			SimpleUi::followChannel(id);
		else
			rsGxsChannels->subscribeToChannel(id, false);
		RsQThreadUtils::postToObject([self]() { if(self) self->refresh(); }, qApp);
	});
}

/******************************************************************************/
/*                                 Settings                                   */
/******************************************************************************/

SimpleSettingsPage::SimpleSettingsPage(QWidget *parent): QWidget(parent)
{
	QVBoxLayout *page = new QVBoxLayout(this);
	page->addWidget(makeTitle(tr("Settings")));
	QHBoxLayout *tabs = new QHBoxLayout;
	page->addLayout(tabs);
	mTabs = new QStackedWidget;
	page->addWidget(mTabs, 1);
	QButtonGroup *group = new QButtonGroup(this);
	// Scrolls: the window must fit in the screen of a small laptop.
	QWidget *general_page = new QWidget;
	QScrollArea *general = new QScrollArea;
	general->setObjectName("scroll");
	general->setFrameShape(QFrame::NoFrame);
	general->setWidgetResizable(true);
	general->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
	general->setWidget(general_page);
	mChannels = new SimpleChannelsPage;
	mChannelsTab = nullptr;
	for(const auto& t: std::vector<std::pair<QString,QWidget*>>{ { tr("General"), general }, { tr("Friends"), new SimpleFriendsPage },
	                                                              { tr("Channels"), mChannels } })
	{
		QPushButton *b = new QPushButton(t.first);
		b->setCheckable(true);
		b->setChecked(t.second == general);
		group->addButton(b);
		tabs->addWidget(b);
		mTabs->addWidget(t.second);
		if(t.second == mChannels)
			mChannelsTab = b;
		QWidget *w = t.second;
		connect(b, &QPushButton::clicked, this, [this,w]() { mTabs->setCurrentWidget(w); refresh(); });
	}
	tabs->addStretch(1);

	QVBoxLayout *l = new QVBoxLayout(general_page);
	l->setContentsMargins(0, 0, 8, 0);

	QLabel *folder_title = new QLabel(tr("Where your files go"));
	folder_title->setStyleSheet("font-size: 14pt; font-weight: bold;");
	l->addSpacing(8);
	l->addWidget(folder_title);
	QHBoxLayout *folder = new QHBoxLayout;
	mFolder = new QLabel;
	mFolder->setTextFormat(Qt::PlainText);
	mFolder->setTextInteractionFlags(Qt::TextSelectableByMouse);
	mFolder->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);	// a long path does not widen the window
	QPushButton *change = new QPushButton(tr("Change..."));
	QPushButton *open = new QPushButton(tr("Open"));
	folder->addWidget(mFolder, 1);
	folder->addWidget(change);
	if(SimpleUi::trial())
		change->hide();	// a setting of the node
	folder->addWidget(open);
	l->addLayout(folder);
	mFolderSpace = makeHint(QString());
	l->addWidget(mFolderSpace);
	l->addSpacing(8);
	connect(change, SIGNAL(clicked()), this, SLOT(changeFolder()));
	connect(open, &QPushButton::clicked, this, []() { QDesktopServices::openUrl(QUrl::fromLocalFile(mediaFolders().value(0))); });

	mRemember = new QCheckBox(tr("Open without asking for the password"));
	mRememberState = makeHint(QString());
	if(SimpleUi::remembered() != SimpleUi::NOT_POSSIBLE)
	{
		QLabel *password_title = new QLabel(tr("Password"));
		password_title->setStyleSheet("font-size: 14pt; font-weight: bold;");
		l->addSpacing(8);
		l->addWidget(password_title);
		l->addWidget(mRemember);
		l->addWidget(mRememberState);
		l->addSpacing(8);
	}
	else
		for(QWidget *w: std::initializer_list<QWidget*>{ mRemember, mRememberState })
		{
			w->setParent(this);
			w->hide();
		}
	connect(mRemember, &QCheckBox::clicked, this, [this](bool on) { SimpleUi::setRemember(on); showRemember(); });
	showRemember();

	QLabel *infos = new QLabel(tr("Films and series"));
	infos->setStyleSheet("font-size: 14pt; font-weight: bold;");
	l->addSpacing(8);
	l->addWidget(infos);

	l->addWidget(makeHint(SimpleUi::trial()? tr("Language of the files proposed first when their name says it:")
	                                       : tr("Language of the summaries, and of the files proposed first when their name says it:")));
	QComboBox *language = makeCombo();
	language->addItem(tr("Automatic"), QString());
	language->addItem(QString::fromUtf8("Français"), "fr");
	language->addItem("English", "en");
	language->setCurrentIndex(qMax(0, language->findData(Settings->valueFromGroup("SimpleUi", "InfoLanguage", QString()).toString())));
	connect(language, QOverload<int>::of(&QComboBox::activated), this, [language](int i)
	{ Settings->setValueToGroup("SimpleUi", "InfoLanguage", language->itemData(i).toString()); });
	QHBoxLayout *line = new QHBoxLayout;
	line->addWidget(language);
	line->addStretch(1);
	l->addLayout(line);

	l->addSpacing(8);
	QLabel *about = makeHint(tr("TMDB key. Without it, summaries come from Wikipedia. With it, they come from The Movie Database: rating, "
	                            "titles of the episodes, a poster for each season.\n"
	                            "The key is free: make an account on themoviedb.org, then open themoviedb.org/settings/api, ask for a key and "
	                            "paste it here. Either of the two keys shown there works. RetroShare uses it through Tor only."));
	about->setTextInteractionFlags(Qt::TextSelectableByMouse);
	l->addWidget(about);

	QHBoxLayout *bar = new QHBoxLayout;
	mKey = new QLineEdit;
	mKey->setPlaceholderText(tr("Paste your TMDB key"));
	mKey->setText(Settings->valueFromGroup("SimpleUi", "TmdbKey", QString()).toString());
	mKey->setCursorPosition(0);
	mKey->setEchoMode(QLineEdit::PasswordEchoOnEdit);	// not on a screenshot
	mSave = new QPushButton(tr("Check and save"));
	mSave->setObjectName("primary");
	mRemove = new QPushButton(tr("Remove"));
	mRemove->setVisible(!mKey->text().isEmpty());
	bar->addWidget(mKey, 1);
	bar->addWidget(mSave);
	bar->addWidget(mRemove);
	l->addLayout(bar);

	mState = makeHint(mKey->text().isEmpty()? QString() : tr("A key is saved."));
	l->addWidget(mState);
	QLabel *notice = makeHint(tr("This product uses the TMDB API but is not endorsed or certified by TMDB."));
	l->addWidget(notice);
	if(SimpleUi::trial())
	{
		// No web lookup in the trial (torWeb()), and the friend server is a setting of the node: both are shown, not usable.
		for(QWidget *w: std::initializer_list<QWidget*>{ about, mKey, mSave, mRemove, mState, notice })
			w->setEnabled(false);
		mState->setText(tr("Not used in the trial."));

		QLabel *server_title = new QLabel(tr("Friend server"));
		server_title->setStyleSheet("font-size: 14pt; font-weight: bold;");
		l->addSpacing(8);
		l->addWidget(server_title);
		QLabel *server_about = makeHint(tr("A friend server finds friends for you, through Tor. Only Tor nodes can use it: "
		                                   "the profiles created as Tor nodes, with the Tor that RetroShare starts itself."));
		QCheckBox *server_on = new QCheckBox(tr("Find friends for me"));
		server_on->setChecked(rsFriendServer && rsFriendServer->isEnabled());
		QLineEdit *server_address = new QLineEdit;
		server_address->setPlaceholderText(tr("Address of the friend server"));
		if(rsFriendServer)
			server_address->setText(QString::fromStdString(rsFriendServer->friendsServerAddress()));
		server_address->setCursorPosition(0);
		QLabel *server_state = makeHint(rsFriendServer? tr("Not changed by the trial: it is set in the classic interface.")
		                                                 : tr("Not available on this node."));
		for(QWidget *w: std::initializer_list<QWidget*>{ server_about, server_on, server_address, server_state })
		{
			w->setEnabled(false);
			l->addWidget(w);
		}
	}

	QLabel *interface_title = new QLabel(tr("Interface"));
	interface_title->setStyleSheet("font-size: 14pt; font-weight: bold;");
	l->addSpacing(16);
	l->addWidget(interface_title);
	l->addWidget(makeHint(tr("The classic interface has everything: forums, chat, mail, all the options. Your friends, channels and "
	                         "downloads stay the same. To come back here: Preferences, Appearance.")));
	if(SimpleUi::trial())
		l->addWidget(makeHint(tr("This is a trial: it changes none of your settings, and RetroShare starts in the classic interface.")));
	QPushButton *classic = new QPushButton(tr("Classic interface"));
	QHBoxLayout *classic_line = new QHBoxLayout;
	classic_line->addWidget(classic);
	classic_line->addStretch(1);
	l->addLayout(classic_line);
	l->addStretch(1);

	// The version, to copy in a report; the library's in the tooltip.
	QLabel *version = makeHint(tr("Version %1").arg(RsApplication::retroshareVersion()));
	version->setTextInteractionFlags(Qt::TextSelectableByMouse);
	version->setToolTip(tr("Library: %1").arg(QString::fromUtf8(RsInit::libRetroShareVersion())));
	l->addWidget(version);
	connect(classic, SIGNAL(clicked()), this, SIGNAL(classicWanted()));

	connect(mSave, SIGNAL(clicked()), this, SLOT(saveKey()));
	connect(mKey, SIGNAL(returnPressed()), this, SLOT(saveKey()));
	connect(mRemove, &QPushButton::clicked, this, [this]()
	{
		Settings->setValueToGroup("SimpleUi", "TmdbKey", QString());
		mKey->clear();
		mRemove->hide();
		mState->setText(tr("Key removed: summaries come from Wikipedia."));
	});
}

void SimpleSettingsPage::showFolder()
{
	const QString dir = mediaFolders().value(0);
	static const int LONGEST = 560;	// pixels: beside the two buttons, in the smallest window
	mFolder->setToolTip(QDir::toNativeSeparators(dir));
	mFolder->setText(mFolder->fontMetrics().elidedText(mFolder->toolTip(), Qt::ElideMiddle, LONGEST));

	// A slow or sleeping disk must not freeze the window.
	QPointer<SimpleSettingsPage> self(this);
	RsThread::async([self,dir]()
	{
		const QStorageInfo disk(dir);
		const qint64 left = disk.isValid()? disk.bytesAvailable() : -1;
		RsQThreadUtils::postToObject([self,left]()
		{
			if(self && left >= 0)
				self->mFolderSpace->setText(tr("%1 free").arg(misc::friendlyUnit(quint64(left))));
		}, qApp);
	});
}

void SimpleSettingsPage::showRemember()
{
	const SimpleUi::Remember r = SimpleUi::remembered();
	mRemember->setChecked(r != SimpleUi::ASKED);
	mRememberState->setText(
	    r == SimpleUi::REMEMBERED? tr("This computer remembers it. Whoever uses your session on this computer can open RetroShare. "
	                                  "Uncheck it to be asked at each start, or to open another profile.") :
	    r == SimpleUi::NEXT_TIME?  tr("You type it once more at the next start, then no longer.") :
	    r == SimpleUi::REFUSED?    tr("This computer did not keep it (no keyring, or it is locked): RetroShare asks for it at each start.") :
	                               tr("RetroShare asks for it at each start."));
}

void SimpleSettingsPage::changeFolder()
{
	const QStringList before = mediaFolders();
	const QString chosen = QFileDialog::getExistingDirectory(this, tr("Where your files go"), before.value(0));
	if(chosen.isEmpty() || !rsFiles)
		return;
	QString dir = QDir(chosen).absolutePath();
	if(dir == before.value(0))
		return;

	// The folder of the downloads is shared. One that has other files gets a folder of its own inside: they stay private.
	if(!before.contains(dir) && !QDir(dir).entryList(QDir::AllEntries | QDir::Hidden | QDir::System | QDir::NoDotAndDotDot).isEmpty())
		dir = QDir(dir).filePath("RetroShare");
	if(dir == before.value(0))
		return;
	bool usable = QDir().mkpath(dir);
	if(usable)
	{
		QTemporaryFile test(dir + "/.simple-XXXXXX");
		usable = test.open();
	}
	const bool shared = rsFiles->getShareDownloadDirectory();
	if(!usable || !rsFiles->setDownloadDirectory(dir.toUtf8().constData()))
	{
		QMessageBox::warning(this, tr("Where your files go"), tr("RetroShare cannot write in \"%1\". Nothing is changed.").arg(QDir::toNativeSeparators(dir)));
		return;
	}
	if(shared && !rsFiles->getShareDownloadDirectory())
		rsFiles->shareDownloadDirectory(true);
	QStringList former = before;
	former.removeAll(dir);
	Settings->setValueToGroup("SimpleUi", "FormerFolders", former);
	showFolder();
	QMessageBox::information(this, tr("Where your files go"), tr("Your next downloads go to:\n%1\n\nThe files you already have stay where they are, and in My media. "
	                         "The downloads that are running end in the former folder.").arg(QDir::toNativeSeparators(dir)));
}

void SimpleSettingsPage::refresh()
{
	showFolder();
	QWidget *w = mTabs->currentWidget();
	if(w && w->metaObject()->indexOfSlot("refresh()") >= 0)
		QMetaObject::invokeMethod(w, "refresh", Qt::QueuedConnection);
}

void SimpleSettingsPage::saveKey()
{
	const QString key = mKey->text().simplified().remove(' ');
	if(key.isEmpty() || !mSave->isEnabled())
		return;
	mSave->setEnabled(false);
	mState->setText(tr("Checking the key with TMDB, through Tor..."));
	checkKey(key, 5);
}

// Its own request: torGet() does not tell a wrong key from a site that does not answer.
void SimpleSettingsPage::checkKey(const QString& key, int tries)
{
	QNetworkAccessManager *nam = torWeb();
	const int circuit = sWebCircuit;
	QNetworkReply *reply = nam? nam->get(webRequest(tmdbUrl("authentication", {}, key), key)) : nullptr;
	if(!reply)
	{
		mSave->setEnabled(true);
		mState->setText(tr("Tor is not running: try again in a moment."));
		return;
	}
	connect(reply, &QNetworkReply::finished, this, [this,reply,key,tries,circuit]()
	{
		reply->deleteLater();
		const int status = reply->attribute(QNetworkRequest::HttpStatusCodeAttribute).toInt();
		if(status != 200 && status != 401 && tries > 1)
		{
			if(circuit == sWebCircuit)
				++sWebCircuit;	// another Tor exit
			QTimer::singleShot(500, this, [this,key,tries]() { checkKey(key, tries - 1); });
			return;
		}
		mSave->setEnabled(true);
		if(status == 401)
		{
			mState->setText(tr("TMDB refuses this key: check that all of it was copied. It was not saved."));
			return;
		}
		Settings->setValueToGroup("SimpleUi", "TmdbKey", key);
		mKey->setText(key);
		mKey->setCursorPosition(0);
		mRemove->show();
		mState->setText(status == 200? tr("The key works: it is used from now on.") : tr("Saved, but TMDB did not answer: not checked yet."));
	});
}

/******************************************************************************/
/*                                  Window                                    */
/******************************************************************************/

SimpleWindow::SimpleWindow(QWidget *parent): QMainWindow(parent), mEvents(0)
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
	mMenu->addItems({ tr("Search"), tr("Downloads"), tr("My media") });
	sl->addWidget(mMenu, 1);

	mSettings = new QPushButton(tr("Settings"));
	mSettings->setObjectName("side");
	mSettings->setCheckable(true);
	sl->addWidget(mSettings);
	if(SimpleUi::trial())
	{
		QPushButton *classic = new QPushButton(tr("Classic interface"));
		classic->setObjectName("side");
		classic->setToolTip(tr("End the trial"));
		sl->addWidget(classic);
		connect(classic, SIGNAL(clicked()), this, SLOT(backToClassic()));
	}
	QPushButton *quit = new QPushButton(tr("Quit"));
	quit->setObjectName("side");
	quit->setToolTip(tr("Stop RetroShare"));
	sl->addWidget(quit);

	// Which build this is: SIMPLE_BUILD goes up at each version given to somebody.
	QLabel *build = new QLabel(QString("Simple %1 - %2").arg(SIMPLE_BUILD)
	                           .arg(QLocale::c().toDateTime(QString(__DATE__ " " __TIME__).simplified(), "MMM d yyyy hh:mm:ss").toString("yyyy-MM-dd hh:mm")));
	build->setObjectName("build");
	build->setTextInteractionFlags(Qt::TextSelectableByMouse);
	sl->addWidget(build);
	connect(quit, SIGNAL(clicked()), this, SLOT(quit()));
	h->addWidget(side);

	mPages = new QStackedWidget;
	mPages->addWidget(new SimpleSearchPage);
	mPages->addWidget(new SimpleDownloadsPage);
	mPages->addWidget(new SimpleMediaPage);
	SimpleSettingsPage *settings = new SimpleSettingsPage;
	mPages->addWidget(settings);
	for(int i = 0; i < mPages->count(); ++i)
		mPages->widget(i)->setContentsMargins(24, 16, 24, 16);
	h->addWidget(mPages, 1);

	setCentralWidget(central);

	connect(mMenu, SIGNAL(currentRowChanged(int)), this, SLOT(showPage(int)));
	connect(settings, SIGNAL(classicWanted()), this, SLOT(backToClassic()));
	connect(mSettings, &QPushButton::clicked, this, [this]()
	{
		mMenu->setCurrentRow(-1);
		showPage(mPages->count() - 1);
	});
	mMenu->setCurrentRow(0);

	// A finished archive with music or videos is unpacked at once, the others when asked.
	QPointer<SimpleWindow> self(this);
	if(rsEvents && SimpleArchives::available())
		rsEvents->registerEventsHandler([self](std::shared_ptr<const RsEvent> event)
		{
			const auto *ev = dynamic_cast<const RsFileTransferEvent*>(event.get());
			if(!ev || ev->mFileTransferEventCode != RsFileTransferEventCode::DOWNLOAD_COMPLETE)
				return;
			const RsFileHash hash = ev->mHash;
			RsQThreadUtils::postToObject([self,hash]() { if(self) self->downloaded(hash); }, qApp);
		}, mEvents, RsEventType::FILE_TRANSFER);

	QTimer *count = new QTimer(this);
	connect(count, SIGNAL(timeout()), this, SLOT(countDownloads()));
	count->start(2000);
}

SimpleWindow::~SimpleWindow()
{
	if(rsEvents && mEvents)
		rsEvents->unregisterEventsHandler(mEvents);
}

void SimpleWindow::downloaded(const RsFileHash& hash)
{
	FileInfo info;
	if(!isVisible() || !rsFiles || !rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info))
		return;
	const QString path = QString::fromUtf8(info.path.c_str());
	// In several files, it is not known here when the last one has come: only when asked.
	if(SimpleUnpack::isArchive(path) && !SimpleUnpack::volumeOf(QFileInfo(path).fileName()) && QFileInfo::exists(path))
		SimpleArchives::instance()->unpackIfMedia(path);
}

// How many are on their way, beside "Downloads": seen from every page.
void SimpleWindow::countDownloads()
{
	if(!rsFiles || !isVisible())
		return;
	int n = 0;
	for(const RsFileHash& hash: downloadsNow())
	{
		FileInfo info;
		n += rsFiles->FileDetails(hash, RS_FILE_HINTS_DOWNLOAD, info) && info.downloadStatus != FT_STATE_COMPLETE;
	}
	mMenu->item(1)->setText(n? tr("Downloads (%1)").arg(n) : tr("Downloads"));
}

void SimpleWindow::showPage(int row)
{
	if(row < 0)
		return;
	mSettings->setChecked(row == mPages->count() - 1);
	mPages->setCurrentIndex(row);

	// The pages refresh only while shown: refresh the one that appears at once.
	QWidget *page = mPages->currentWidget();
	if(page && page->metaObject()->indexOfSlot("refresh()") >= 0)
		QMetaObject::invokeMethod(page, "refresh", Qt::QueuedConnection);
}

void SimpleWindow::showChannel(const QString& id)
{
	mSettings->click();
	static_cast<SimpleSettingsPage*>(mPages->currentWidget())->showChannel(id);
}

void SimpleSettingsPage::showChannel(const QString& id)
{
	mChannelsTab->click();
	mChannels->showChannel(id);
}

void SimpleWindow::backToClassic()
{
	SimpleUi::leave();
}

void SimpleWindow::closeEvent(QCloseEvent *event)
{
	// No tray icon in the simple interface: closing the window quits RetroShare, as the user expects. It ends a trial.
	// Its own question, not the classic one.
	event->ignore();

	if(SimpleUi::trial())
		backToClassic();
	else
		quit();
}

void SimpleWindow::quit()
{
	if(QMessageBox::question(this, tr("Quit"), tr("Quit RetroShare? Your downloads stop until you start it again."))
	        == QMessageBox::Yes)
		QCoreApplication::quit();
}
