/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleWindow.h                                *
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
#pragma once

#include <QDateTime>
#include <QElapsedTimer>
#include <QHash>
#include <QImage>
#include <QMainWindow>
#include <QPixmap>
#include <QWidget>
#include <map>
#include <set>

#include "SimpleMusic.h"
#include "retroshare/rstypes.h"
#include "retroshare/rsfiles.h"
#include "retroshare/rsevents.h"
#include "retroshare/rsgxscommon.h"
#include "retroshare/rsgxsifacetypes.h"

class QCheckBox;
class QComboBox;
class QLabel;
class QLineEdit;
class QListWidget;
class QListWidgetItem;
class QPushButton;
class QShowEvent;
class QStackedWidget;
class QTextBrowser;
class QTimer;
class QTreeWidget;
class QTreeWidgetItem;

/// What is new: the latest posts of all subscribed channels in one grid. In the search page, as long as nothing is typed.
class SimpleNewsPage: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleNewsPage(QWidget *parent = nullptr);
	~SimpleNewsPage() override;

	struct Post
	{
		QString title;
		QString channel;
		QString channelId;
		QString category;
		QString text;
		qint64 publishTs = 0;
		QByteArray thumbnail;
		std::vector<RsGxsFile> files;
		QString fileNames;	// of its attachments and linked files, one per line: they tell series and seasons
	};

	struct Tile { int post; QString title; QPixmap poster; };
	void setKind(const QString& kind);
	void setWords(const QString& words);
	std::vector<Tile> tiles() const;	///< the posts with the words given, for the results of a search
	void openPost(int index);

signals:
	void postsChanged();

private slots:
	void refresh();
	void open(QListWidgetItem *item);

protected:
	void showEvent(QShowEvent *event) override;

private:
	void showPosts(const std::vector<Post>& posts);
	void fillGrid();
	bool isShown(const Post& p) const;
	void openSeries(const QString& key);

	QString mWords;	// of the title: among all the posts, not only the latest
	QListWidget *mGrid;
	QLabel *mInfo;
	QTimer *mTimer;
	QTimer *mSoon;	// a reload shortly after channel events, one for a burst
	RsEventsHandlerId_t mEventHandlerId;
	std::vector<Post> mPosts;
	std::map<QString,std::vector<int>> mSeries;	// in the Series view: the posts of each series, latest first
	std::map<QString,QString> mSeriesName;
	QString mFilter = "all";	// as SimpleSearchPage::mKind
	bool mLoading;
	bool mAgain;	// an event came during a load: load again after it
};

/// Search the network for files, download them.
class SimpleSearchPage: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleSearchPage(QWidget *parent = nullptr);
	~SimpleSearchPage() override;

protected:
	bool eventFilter(QObject *object, QEvent *event) override;

private slots:
	void search();
	void download(QTreeWidgetItem *item);
	void downloadSelected();
	void showButtons();
	void showArrived();
	void lookUpVisiblePosters();
	void sendSearch();
	void showStates();	// Download or Cancel, on the buttons of the files
	void showEveryFile();
	void postsFound();
	void openFilm(QListWidgetItem *item);
	void backToFilms();
	void showOthers();
	void searchOtherTitles();
	void downloadSeason();

private:
	/// A film or a series Wikipedia knows, with its English and French titles.
	struct Film
	{
		QString en, fr;	// page titles, "The Matrix", "Matrix (film)"; empty if there is no such page
		QString year;
		QString picture;	// address of its poster
		QString country;	// "us", "uk"...: of a series, when its page says it
		int known = 0;	// how long its page is: tells the best known of the series that have the same name
		bool series = false;
		bool asked = false;	// its English page was asked for a poster
		bool looked = false;	// its poster was looked up by its name, or its picture asked
		bool guessed = false;	// a series that only the names of its files tell
		bool there = false;	// a friend has a file of it: only these are shown
		bool sure = false;	// and that file has its year
		bool wide = false;	// that picture is wider than high: the title only
		QByteArray data;	// the poster once it came
		bool album = false;	// a music album, shown as a series of one season: its songs are the episodes
		SimpleMusic::Album music;
		std::set<int> found;	// its songs that have a file
		int stated = 0;	// files whose name says this album
		int whole = 0;	// files that are the whole album
		QString title(bool french) const;	// as shown: without what is in brackets
	};
	struct Found { RsFileHash hash; std::string name; uint64_t size; int query; };

	void addResult(const RsFileHash& hash, const std::string& name, uint64_t size, int query);
	/// A file of the series shown, and what its name says; season SEASON_OTHER, episode -1 when it says nothing.
	struct EpisodeFile
	{
		RsFileHash hash;
		QString name;
		uint64_t size;
		int season, episode;
		std::map<int,int> sources;	// by query, as in addResult()
		SimpleMusic::Place place;	// in the album
		int count() const { int n = 0; for(const auto& s: sources) n = std::max(n, s.second); return n; }
	};
	struct EpisodeInfo { QString title, summary, date; };
	/// What TMDB says of a season; without a TMDB key there is none.
	struct SeasonInfo { QString poster, summary; bool asked = false; std::map<int,EpisodeInfo> episodes; };

	bool seriesView() const { return mFilm >= 0 && mFilms[mFilm].series; }
	void addEpisodeFile(const Found& f, bool other);
	void addAlbumFile(const Found& f);

	/// Music: the albums Wikipedia knows by these words, then the files that are songs of them.
	struct MusicFile { QString name; quint64 size; SimpleMusic::FileName parts; QSet<int> albums; };
	bool albumView() const { return mFilm >= 0 && mFilms[mFilm].album; }
	void searchAlbums(const QString& query);
	void askAlbums(const QString& lang, const QString& query);
	void askAlbumPages(const QString& lang, const QStringList& titles, std::map<QString,Film> albums);
	void albumsAnswered();
	void lookForAlbums();
	void placeInAlbums(MusicFile& file, size_t first);
	bool addUnknownAlbums();
	void showAlbums();
	QString seasonName(int season) const;
	void showSeasons();	// the buttons, then the episodes of the season chosen
	void showEpisodes();
	void showEpisodeButtons();
	void showAlbumCopies();
	void fillEpisodeRow(QTreeWidgetItem *row, const EpisodeFile& f) const;
	QString bestFile(const QStringList& hashes) const;
	QStringList bestFilesOfSeason(uint64_t *size) const;
	void requestEpisodes(const QStringList& hashes);
	void clearDetails();
	void askDetails();
	void askWikipedia(const QString& lang);
	void askWikidata(const QString& id, const QString& lang);
	void askTmdb(const QStringList& titles);
	void showTmdb(const QJsonObject& about);
	void askSeason(int season);
	void showDetails();

	bool request(const QString& name, const RsFileHash& hash, uint64_t size);
	bool request(QTreeWidgetItem *item);	// false if it is already there or downloading
	void searchFiles(const QStringList& queries);
	void askFilms(const QString& lang, const QString& query, bool series);
	void addFilms(const QString& lang, bool series, const QByteArray& page_list);
	void showFilms();
	void fetchPosters();
	void findPosterOnPage(size_t film);
	void recheckFilms();
	void askEnglishPosters();
	QPixmap posterOfFilm(const Film& f) const;
	void filmsFailed(const QString& why);
	void showBack();
	bool isOfKind(const QString& file) const;
	bool isFileOfFilm(const QString& file) const { return isFileOf(mFilms[mFilm], file); }
	bool isFileOf(const Film& f, const QString& file) const;
	bool isOfThisNamesake(const Film& f, const QString& file) const;
	QStringList typedQueries() const;	// the words typed, with their accents and without
	QStringList titleQueries(const Film& f) const;
	void useQueries(const QStringList& queries);
	bool anyAnswer() const;
	void lookForFilms();
	void noteUnknownSeries(const QString& file);
	bool addUnknownSeries();
	void lookUpPosters();	// which films have a file, among what arrived
	QString shownTitle(const Film& f) const;
	void showCount();
	void gotFiles(uint32_t request, const std::vector<TurtleFileInfoV2>& results);

	QStackedWidget *mViews;	// the posters, the files, what is new
	SimpleNewsPage *mNews;
	QPushButton *mEveryFile;
	std::set<RsFileHash> mDownloads;	// at the last look
	QStringList mSeasonRunning;	// the files of the season shown, when all of them are downloading
	QListWidget *mGrid;
	QPushButton *mBack;
	QPushButton *mGet;
	QTimer *mButtonsTimer;
	QTimer *mArrivedTimer;
	std::vector<Found> mArrived;	// results not in the list yet
	QHash<QString,QTreeWidgetItem*> mRows;	// the rows of mResults by hash
	QPushButton *mOthers;	// shows the files that have the words of the film but may be another one
	QLabel *mFilmTitle;
	QLabel *mFilmPoster;
	QWidget *mDetails;	// poster, facts and summary of the film or the series
	QLabel *mFacts;
	QTextBrowser *mSummary;
	QWidget *mSeasonBar;
	QWidget *mSeasonButtons;
	QPushButton *mGetSeason;
	QTreeWidget *mEpisodes;	// in place of mResults for a series
	QString mKind;	// "all", "films", "series", "music", "software", "games" or "other"
	bool mAllFiles;	// every file with the words, whatever the kind
	std::vector<Film> mFilms;
	std::vector<SimpleMusic::Copy> mCopies;	// of the album shown: the files that were made together, the best first
	QHash<QString,int> mCopySongs;	// by hash: how many songs its copy has
	QHash<QString,MusicFile> mMusic;	// by hash, all that came for this search
	size_t mAlbumsPlaced = 0;	// the files were compared with these ones, the first of mFilms
	int mFilm;	// the one whose files are shown, -1 for none
	uint32_t mFilmsCount;	// answers to an older question about films are dropped
	int mPending;	// Wikipedias still to answer
	int mPosterDownloads;
	int mPosterLookups = 0;	// by name
	bool mFilmsRefused;	// a Wikipedia did not answer
	std::vector<Found> mHidden;	// files behind mOthers

	QLineEdit *mQuery;
	QTreeWidget *mResults;
	QLabel *mInfo;
	uint32_t mSearchCount;	// results of the current search only: an answer to an older one is dropped
	QStringList mQueries;	// the words of the current file search: both titles of a film
	QTimer *mRetryTimer;	// sends the search again while nothing came
	/// What the friends answered to a search. They do not answer the same one again: it is kept for a while.
	struct KeptSearch
	{
		QDateTime when;
		int sends = 0;
		int answered = 0;	// the sending whose results are kept, 0 before the first result
		std::vector<Found> files;
	};
	std::map<QString,KeptSearch> mKeptSearches;	// by their words
	struct Request { QString query; int sending; };
	std::map<uint32_t,Request> mRequests;	// the network searches sent, by id
	std::set<QString> mNamesSeen;	// files already compared with the films
	std::map<QString,std::pair<QString,std::set<int>>> mUnknownSeries;	// by key: name, episodes; not among mFilms
	QStringList mOtherTitles;	// searches still to send for the films without a file: their title in the other language
	QTimer *mOtherTitlesTimer;
	QElapsedTimer mFilmsSince;
	RsEventsHandlerId_t mEventHandlerId;
	int mSends;	// times the current search was sent
	QTimer *mLookupTimer;	// posters of the rows on screen, a moment after the list moved
	int mInFlight;	// web lookups running
	std::set<QString> mAsked;	// names already looked up for the current search

	QHash<QString,EpisodeFile> mEpisodeFiles;	// by hash
	std::map<int,std::map<QString,QStringList>> mBySeason;	// season -> episode key -> hashes
	std::map<int,SeasonInfo> mSeasonInfo;
	QList<int> mShownSeasons;	// the ones that have a button
	int mSeason;
	bool mSeasonChosen;	// by the user: no longer moved to the first season found
	uint32_t mDetailsCount;	// answers about another film are dropped
	int mTmdbId;	// of the series shown, 0 if TMDB does not know it
	QString mFactsText, mSummaryText, mSource;
};

/// Downloads in progress and done, in plain words.
class SimpleDownloadsPage: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleDownloadsPage(QWidget *parent = nullptr);
	~SimpleDownloadsPage() override;

private slots:
	void refresh();
	void updateButtons();
	void pauseOrResume();
	void cancel();
	void openFolder();
	void play();

private:
	static RsFileHash hashOf(const QTreeWidgetItem *row);
	QList<QTreeWidgetItem*> selectedUnfinished() const;
	void showPoster(QTreeWidgetItem *row);
	void lookUpPosters();

	QTreeWidget *mList;
	QPushButton *mPause;
	QPushButton *mCancel;
	QPushButton *mOpen;
	QPushButton *mPlay;
	QTimer *mTimer;
	QStringList mPlayLinks;	// links made to play files still downloading, removed with the page
	int mLookups;	// web lookups running
	std::set<QString> mAsked;	// film and series names already looked up since the start
};

/// The films, series and music already downloaded: found again by name, and played.
class SimpleMediaPage: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleMediaPage(QWidget *parent = nullptr);

protected:
	bool eventFilter(QObject *object, QEvent *event) override;

private slots:
	void refresh();
	void fill();
	void open();
	void openFolder();
	void deleteSelected();
	void deleteArchive();
	void showUnpacking();
	void placeOnTile();
	void back();
	void selectionChanged();
	void lookUpPosters();

private:
	QListWidgetItem *selectedItem() const;	// nullptr unless exactly one is selected

	/// series: shown with others as one tile, the episodes of a series or the songs of a folder (music too).
	/// archive: the one the file came out of, if it is still there; its own path for an archive with nothing to play in it.
	struct Media
	{
		QString path; QString name; QString key; bool series; bool music; qint64 when; quint64 size;
		QString top;	// the download folder it is in
		QString archive;
		QString cover;	// picture in the folder of an album
	};
	static void placeInAlbums(std::vector<Media>& found, const std::map<QString,QString>& unpacked, const std::map<QString,QString>& pictures);
	static QString archiveLabel(const Media& m);
	bool coverOf(const Media& m, QPixmap& cover) const;
	void removeFiles(const QStringList& paths);
	std::vector<int> together(const QString& key) const;	// the files of one tile, in their order

	QLineEdit *mSearch;
	QListWidget *mGrid;
	QLabel *mInfo;
	QPushButton *mPlay;
	QPushButton *mFolder;
	QPushButton *mDelete;
	QWidget *mOnTile;	// Play and Delete on the selected tile
	QListWidgetItem *mTile;	// that tile
	QPushButton *mBack;
	std::vector<Media> mMedia;	// latest first
	QString mSeries;	// the series or the album whose files are shown, by its key; empty for all
	std::set<QString> mAsked;	// names looked up on the web since the start
	int mLookups;
	bool mLoading;
	bool mAgain;	// to be read again once it is loaded
	QPushButton *mDeleteArchive;
	QString mArchive;	// the one the selected tile came out of
	std::map<QString,QImage> mCovers;	// by path
};

/// The node's own invite, adding a friend from an invite, the friends and how they are connected.
class SimpleFriendsPage: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleFriendsPage(QWidget *parent = nullptr);

private slots:
	void refresh();
	void copyInvite();
	void addFriend();

private:
	void removeFriend(const QString& id, const QString& name);

	QLineEdit *mOwnInvite;
	QLineEdit *mFriendInvite;
	QTreeWidget *mFriends;
	QStringList mShown;	// what the list shows: filled again only when it changes, not under the mouse
	QLabel *mFriendServerState;
	QTimer *mTimer;
};

/// The channels this node knows (brought by friends): follow or stop following them.
class SimpleChannelsPage: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleChannelsPage(QWidget *parent = nullptr);
	~SimpleChannelsPage() override;

	/// films, series, music, games, software or other, from the name of a channel.
	static QString guessCategory(const QString& name);
	void showChannel(const QString& id);

protected:
	void showEvent(QShowEvent *event) override;
	bool eventFilter(QObject *object, QEvent *event) override;

private slots:
	void refresh();
	void showButtons();
	void toggleFollow();
	void selectionChanged();
	void categoryChanged(int index);
	void sortChanged(int column, Qt::SortOrder order);

private:
	void fill();

	QTreeWidget *mList;	// columns: followed, name, category, latest post, friends following
	std::vector<RsGroupMetaData> mChannels;	// the last list loaded
	QString mWanted;	// the channel to select once the list is there
	QComboBox *mCategory;
	QPushButton *mFollow;
	QLabel *mInfo;
	QTimer *mTimer;
	QTimer *mSoon;
	QTimer *mButtonsTimer;	// the buttons of the rows on screen, shortly after a scroll or a resize
	RsEventsHandlerId_t mEventHandlerId;
	bool mLoading;
	bool mAgain;
};

/// What the user can set in the simple interface.
class SimpleSettingsPage: public QWidget
{
	Q_OBJECT
public:
	explicit SimpleSettingsPage(QWidget *parent = nullptr);
	void showChannel(const QString& id);	// in the Channels tab

signals:
	/// The user goes to the classic interface.
	void classicWanted();

private slots:
	void refresh();
	void saveKey();

	void changeFolder();
	void showFolder();

private:
	void checkKey(const QString& key, int tries);

	QStackedWidget *mTabs;
	SimpleChannelsPage *mChannels;
	QPushButton *mChannelsTab;
	QLabel *mFolder;	// where the downloads go
	QLabel *mFolderSpace;
	QCheckBox *mRemember;
	QLabel *mRememberState;
	void showRemember();
	QLineEdit *mKey;
	QPushButton *mSave;
	QPushButton *mRemove;
	QLabel *mState;
};

/// The window of the simple interface: a side menu and its pages.
class SimpleWindow: public QMainWindow
{
	Q_OBJECT
public:
	explicit SimpleWindow(QWidget *parent = nullptr);
	~SimpleWindow() override;

protected:
	void closeEvent(QCloseEvent *event) override;

private slots:
	void showPage(int row);
	void showChannel(const QString& id);
	void backToClassic();
	void quit();
	void countDownloads();

private:
	QListWidget *mMenu;
	QPushButton *mSettings;	// at the bottom, apart from the menu
	QStackedWidget *mPages;
	void downloaded(const RsFileHash& hash);
	RsEventsHandlerId_t mEvents;	// of the file transfer
};
