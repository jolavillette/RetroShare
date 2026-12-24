/*******************************************************************************
 * retroshare-gui/src/gui/chat/ChatWidget.h                                    *
 *                                                                             *
 * LibResAPI: API for local socket server                                      *
 *                                                                             *
 * Copyright (C) 2011, Retroshare Team <retroshare.project@gmail.com>          *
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

#ifndef CHATWIDGET_H
#define CHATWIDGET_H

#include "ChatLobbyUserNotify.h"
#include "ChatStyle.h"
#include "gui/common/HashBox.h"
#include "gui/common/RsButtonOnText.h"
#include "gui/style/RSStyle.h"

#include <retroshare/rschats.h>
#include <retroshare/rsfiles.h>
#include <retroshare/rsstatus.h>

#include <QCompleter>
#include <QSet>
#include <QTextCharFormat>
#include <QTextCursor>
#include <QToolButton>
#include <QWidget>

#include <functional>
#include <list>

//For PersonId anchor.
#define PERSONID "PersonId:"

class QAction;
class QTextEdit;
class QPushButton;
class ChatWidget;
class QMenu;
class ImHistoryBrowser;
class HistoryMsg;

namespace Ui {
class ChatWidget;
}

enum class RsChatFlags: uint32_t {
    RS_CHAT_NONE          = 0x0000,
    RS_CHAT_OPEN          = 0x0001,
    RS_CHAT_FOCUS         = 0x0004,
    RS_CHAT_TABBED_WINDOW = 0x0008,
    RS_CHAT_BLINK         = 0x0010,
};

RS_REGISTER_ENUM_FLAGS_TYPE(RsChatFlags);


// a Container for the logic behind buttons in a PopupChatDialog
// Plugins can implement this interface to provide their own buttons
class ChatWidgetHolder
{
public:
	explicit ChatWidgetHolder(ChatWidget *chatWidget) : mChatWidget(chatWidget) {}
	virtual ~ChatWidgetHolder() {}

	// status comes from notifyPeerStatusChanged
	// see rststaus.h for possible values
    virtual void updateStatus(RsStatusValue /*status*/) {}

protected:
	ChatWidget *mChatWidget;
};

class ChatWidget : public QWidget
{
	Q_OBJECT

public:
	enum MsgType { MSGTYPE_NORMAL, MSGTYPE_HISTORY, MSGTYPE_OFFLINE, MSGTYPE_SYSTEM };
	enum ChatType { CHATTYPE_UNKNOWN, CHATTYPE_PRIVATE, CHATTYPE_LOBBY, CHATTYPE_DISTANT };

	explicit ChatWidget(QWidget *parent = 0);
	~ChatWidget();

    void init(const ChatId &chat_id, const QString &title);
    ChatId getChatId();
    ChatType chatType();

    // allow/disallow sendng of messages
    void blockSending(QString msg);
    void unblockSending();

	bool hasNewMessages() { return newMessages; }
	bool isTyping() { return typing; }

	void focusDialog();
	QToolButton* getNotifyButton();
	QWidget* getTitleBar();
	void setNotify(ChatLobbyUserNotify* clun);
	void scrollToAnchor(QString anchor);
	void addToParent(QWidget *newParent);
	void removeFromParent(QWidget *oldParent);

	void setWelcomeMessage(QString &text);
	void addChatMsg(bool incoming, const QString &name, const QDateTime &sendTime, const QDateTime &recvTime, const QString &message, MsgType chatType, const RsChatMsgRef &msgRef = RsChatMsgRef());
	void addChatMsg(bool incoming, const QString &name, const RsGxsId gxsId, const QDateTime &sendTime, const QDateTime &recvTime, const QString &message, MsgType chatType, const RsChatMsgRef &msgRef = RsChatMsgRef());
	// Shows that a message this node sent was delivered or read (mark after its text, rewritten in place)
	void setMessageReceipt(const RsChatMsgRef &msgRef, RsChatReceiptKind kind);
    void updateStatusString(const QString &statusMask, const QString &statusString, bool permanent = false);

	void addToolsAction(QAction *action);

	QString getTitle() { return title; }
	void setTitle(const QString &title);
    RsStatusValue getPeerStatus() { return peerStatus; }
	void setName(const QString &name);

	// Author name of a history line of a chat with GXS identities (chat rooms, distant chats)
	static QString gxsHistoryAuthorName(const HistoryMsg &msg);

	bool setStyle();
	const RSStyle *getStyle() { return &style; }

	// Adds one widget in the chat bar. Used to add e.g. new buttons. The widget should be
	// small enough in size.
	void addChatBarWidget(QWidget *w) ;
	void addTitleBarWidget(QWidget *w);
	void addTopBarWidget(QWidget *w);
	void hideChatText(bool hidden);
	RSButtonOnText* getNewButtonOnTextBrowser();
	RSButtonOnText* getNewButtonOnTextBrowser(QString text);

	// Adds a new horizonal widget in the layout of the chat window.
	void addChatHorizontalWidget(QWidget *w) ;

	bool isActive();
	void setDefaultExtraFileFlags(TransferRequestFlags f) ;
	void pasteText(const QString&);

	const QList<ChatWidgetHolder*> &chatWidgetHolderList() { return mChatWidgetHolder; }

public slots:
    void updateStatus(const ChatId &cid, RsStatusValue status);
	void setUseCMark(const bool bUseCMark);
	void updateCMPreview();

private slots:
	//void pasteCreateMsgLink() ;
	void clearChatHistory();
	void deleteChatHistory();
	void messageHistory();
	void resetStatusBar() ;
	void drawHeldChatMsgs();

signals:
	void infoChanged(ChatWidget*);
	void newMessage(ChatWidget*);
	void aboutToSendMessage(ChatWidget*);	// emitted just before a message or a sticker goes to the core
    void statusChanged(RsStatusValue);
	void textBrowserAskContextMenu(QMenu* contextMnu, QString anchorForPosition, const QPoint point);

protected:
	bool eventFilter(QObject *obj, QEvent *event);
	virtual void showEvent(QShowEvent *event);
	virtual void resizeEvent(QResizeEvent *event);
	virtual bool event(QEvent *event);
	void updateTitle();

private slots:
	void contextMenuTextBrowser(QPoint);
	void contextMenuSearchButton(QPoint);
	void chatCharFormatChanged();

	void fileHashingFinished(QList<HashedFile> hashedFiles);

	void smileyWidget();
	void addSmiley();
	void stickerWidget();
	void sendSticker();

	void addExtraFile();
	void addExtraPicture();
	void on_closeInfoFrameButton_clicked();
	void on_searchButton_clicked(bool bValue);
	void on_searchBefore_clicked();
	void on_searchAfter_clicked();
	void toogle_FindCaseSensitively();
	void toogle_FindWholeWords();
	void toogle_MoveToCursor();
	void toogle_SeachWithoutLimit();

	void on_notifyButton_clicked();

	void on_markButton_clicked(bool bValue);

	void chooseColor();
	void chooseFont();
	void resetFont();
	void resetFonts();
	void setFont();

	void updateLenOfChatTextEdit();
	void sendChat();

    void updatePeersCustomStateString(const ChatId& id, const QString& status_string) ;

	bool fileSave();
	bool fileSaveAs();

	void quote();
	void dropPlacemark();
	void saveSticker();
	void checkVisibleAnchors();

	// Formatting of the chat input (formatting toolbar, shortcuts, input menu)
	void textBold();
	void textItalic();
	void textUnderline();
	void textStrike();
	void textCode();
	void textCodeBlock();
	void textBulletList();
	void markdownToFormatting();
	void showFormatBar(bool show);
	void updateFormatActions();
	void inputContentsChange(int position, int removed, int added);
	void insertedTextAsTyped();

private:
	bool findText(const QString& qsStringToFind);
	bool findText(const QString& qsStringToFind, bool bBackWard, bool bForceMove);
	void removeFoundText();
	void updateStatusTyping();
	void setCurrentFileName(const QString &fileName);

	void colorChanged();
	void setColorAndFont(bool both);
	void setupFormatBar(const QSize &iconSize);
	void mergeFormatOnWordOrSelection(const QTextCharFormat &format);
	void processSettings(bool load);

	uint32_t maxMessageSize();

	void completeNickname(bool reverse);
    QAbstractItemModel *modelFromPeers();

    void shrinkChatTextEdit(bool shrink_me);

    ChatId chatId;
	QString title;
	QString name;
	QString completionWord;
	int completionPosition;

	QColor currentColor;
	QFont  currentFont;

	QString fileName;

	bool newMessages;
	bool typing;
    RsStatusValue peerStatus;

	bool sendingBlocked;
	bool useCMark;

	time_t lastStatusSendTime;

	ChatStyle chatStyle;
	RSStyle style;

	bool firstShow;
	bool inChatCharFormatChanged;
	bool firstSearch;
	bool mViewAtBottom;	// the text browser shows its last line
	QPalette qpSave_leSearch;
	std::map<QTextCursor,QTextCharFormat> smFoundCursor;
	int iCharToStartSearch;
	bool bFindCaseSensitively;
	bool bFindWholeWords;
	bool bMoveToCursor;
	bool bSearchWithoutLimit;
	uint uiMaxSearchLimitColor;
	QColor cFoundColor;
	QString qsLastsearchText;
	QTextCursor qtcCurrent;

	QTextCursor qtcMark;

	int lastUpdateCursorPos;
	int lastUpdateCursorEnd;

	TransferRequestFlags mDefaultExtraFileFlags ; // flags for extra files shared in this chat. Will be 0 by default, but might be ANONYMOUS for chat lobbies.
	QSet<QString> mOwnLinesShown;	// own lines drawn, by send time and text (see addChatMsg())
	QDate lastMsgDate ;

	// Receipts (distant chat): the messages of the peer shown here and not reported read yet, and the last
	// receipt of each message this node sent, by message id
	void flushReadReceipts();
	QString receiptMarkHtml(uint64_t msgId) const;
	std::vector<RsChatMsgRef> mUnreportedReads;
	std::map<uint64_t, RsChatReceiptKind> mReceiptKinds;

	// History drawn a few lines at a time by drawHeldChatMsgs(): the lines init() reads from the history, then the
	// messages added before they are all drawn, in order
	std::list<std::function<void()>> mHeldChatMsgs;
	bool mHoldChatMsgs = false;		// init() is reading the history
	bool mDrawingHeldChatMsg = false;	// drawHeldChatMsgs() is drawing one of mHeldChatMsgs

	QCompleter *completer;
	ImHistoryBrowser* imBrowser;

	QList<int> _chatvsplitter_saved_size;
	bool was_shrinked = false;

	QList<ChatWidgetHolder*> mChatWidgetHolder;
	ChatLobbyUserNotify* notify;

	Ui::ChatWidget *ui;

//    RsEventsHandlerId_t mEventHandlerId_chat ;
    RsEventsHandlerId_t mEventHandlerId_friends ;

	// The formatting toolbar and the button that shows or hides it (at the end: plugins built against the class
	// before them keep its other members at the same place)
	QWidget *mFormatBar = nullptr;
	QToolButton *mFormatButton = nullptr;
	// The part of the input inserted other than by typing (a paste), made as if typed (insertedTextAsTyped())
	int mInsertedFrom = -1;
	int mInsertedTo = -1;
	bool mInsertedCode = false;
};

#endif // CHATWIDGET_H
