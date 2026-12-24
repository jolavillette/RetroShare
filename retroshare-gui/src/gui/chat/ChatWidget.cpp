/*******************************************************************************
 * retroshare-gui/src/gui/chat/ChatWidget.cpp                                  *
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
#include "gui/chat/ChatTiming.h"
#include "ChatWidget.h"
#include "ui_ChatWidget.h"

#include "gui/MainWindow.h"
#include "gui/RetroShareLink.h"
#include "gui/settings/rsharesettings.h"
#include "gui/settings/rsettingswin.h"
#include "gui/settings/RsharePeerSettings.h"
#include "gui/common/StatusDefs.h"
#include "gui/common/FilesDefs.h"
#include "gui/common/Emoticons.h"
#include "gui/chat/ChatLobbyDialog.h"
#include "gui/gxs/GxsIdDetails.h"
#include "gui/RsGUIEventManager.h"
#include "util/misc.h"
#include "util/qtthreadsutils.h"
#include "util/HandleRichText.h"
#include "gui/chat/ChatUserNotify.h"//For BradCast
#include "util/DateTime.h"
#include "util/rsdebug.h"

// Set to 1 to trace chat unread-count bookkeeping to stderr (development diagnostics).
#define DEBUG_CHAT_UNREAD_COUNT 0
#if DEBUG_CHAT_UNREAD_COUNT
#  define CHATCOUNT_DBG RsDbg()
#else
#  define CHATCOUNT_DBG while(false) RsDbg()
#endif

#include "util/imageutil.h"
#include "util/qtthreadsutils.h"
#include "gui/im_history/ImHistoryBrowser.h"

#include <retroshare/rsstatus.h>
#include <retroshare/rsidentity.h>
#include <retroshare/rspeers.h>
#include <retroshare/rshistory.h>
#include <retroshare/rschats.h>
#include <retroshare/rsplugin.h>

#include <QApplication>
#include <QBuffer>
#include <QColorDialog>
#include <QElapsedTimer>
#include <QKeyEvent>
#include <QMenu>
#include <QFontDatabase>
#include <QMessageBox>
#include <QPainter>
#include <QRegularExpression>
#include <QScrollBar>
#include <QStringListModel>
#include <QAbstractTextDocumentLayout>
#include <QTextCodec>
#include <QTextDocument>
#include <QTextBlock>
#include <QTextFragment>
#include <QTextDocumentFragment>
#include <QTextBlock>
#include <QTextList>
#include <QTextStream>
#include <QTimer>
#include <QTextBlock>
#include <QTextFragment>
#include <QToolTip>
#include <QInputDialog>
#include <QRegExp>
#include <QRegularExpression>

#include <time.h>
#include <algorithm>

#define FMM 2.5//fontMetricsMultiplicator
#define FMM_SMALLER 1.8
#define FMM_THRESHOLD 25

// "Markdown to formatting" reads the selection with Qt's own Markdown reader (Qt 5.14 and later, when built with it)
#if QT_VERSION >= QT_VERSION_CHECK(5, 14, 0)
#	if QT_CONFIG(textmarkdownreader)
#		define RS_CHAT_MARKDOWN 1
#	endif
#endif

// The font family of code, inline or in a block. Qt draws <pre> and <tt> in it too.
static const QString CODE_FONT_FAMILY = QStringLiteral("monospace");

/* Linux resolves the generic family "monospace" to its fixed-width font; macOS and Windows do not know the name and
 * draw their proportional default font for it. There the name is mapped, for the whole application, to the
 * fixed-width font Qt picks for the Monospace style hint (Menlo, Courier New), else to the system fixed font, so that
 * code, <pre> and <tt> are drawn fixed-width in the input and in the messages, sent and received. */
static void resolveCodeFontFamily()
{
	static bool done = false;
	if (done)
		return;
	done = true;

	if (QFontInfo(QFont(CODE_FONT_FAMILY)).fixedPitch())
		return;
	QFont hinted(CODE_FONT_FAMILY);
	hinted.setStyleHint(QFont::Monospace);
	QFontInfo fixed(hinted);
	if (!fixed.fixedPitch())
		fixed = QFontInfo(QFontDatabase::systemFont(QFontDatabase::FixedFont));
	if (fixed.fixedPitch())
		QFont::insertSubstitution(CODE_FONT_FAMILY, fixed.family());
}

static void setFormatFamily(QTextCharFormat &format, const QString &family)
{
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
	format.setFontFamily(family);
#endif
#if QT_VERSION >= QT_VERSION_CHECK(5, 13, 0)
	format.setFontFamilies(QStringList(family));
#endif
}

// Code: a fixed-width font. The family is what a receiver with custom fonts on draws it with.
static QTextCharFormat codeCharFormat()
{
	QTextCharFormat format;
	setFormatFamily(format, CODE_FONT_FAMILY);
	format.setFontFixedPitch(true);
	// Monospace, not TypeWriter: on macOS a TypeWriter hint resolves to American Typewriter, which is proportional.
	format.setFontStyleHint(QFont::Monospace);
	return format;
}

// Text that is not code: the family of the chat font.
static QTextCharFormat textCharFormat(const QFont &font)
{
	QTextCharFormat format;
	setFormatFamily(format, font.family());
	format.setFontFixedPitch(false);
	format.setFontStyleHint(QFont::AnyStyle);
	return format;
}

static bool isCodeFormat(const QTextCharFormat &format)
{
	return format.fontFixedPitch();
}

// The formatting of a character format (bold, italic, underline, strikethrough, code), without its font and colour.
static QTextCharFormat formattingOf(const QTextCharFormat &format)
{
	QTextCharFormat formatting;
	if (format.fontWeight() > QFont::Normal)
		formatting.setFontWeight(format.fontWeight());
	if (format.fontItalic())
		formatting.setFontItalic(true);
	if (format.fontUnderline())
		formatting.setFontUnderline(true);
	if (format.fontStrikeOut())
		formatting.setFontStrikeOut(true);
	if (isCodeFormat(format))
		formatting.merge(codeCharFormat());
	return formatting;
}

/* Merges a font and colour (the chat font chosen, a colour) into the selection of the input, or into the text typed
 * next without one. Code stays code: it keeps the code font family and stays marked as code, so that it is still sent
 * as code (in a fixed-width font, no smileys in it). */
static void mergeKeepingCode(QTextEdit *edit, const QTextCharFormat &format)
{
	QTextCharFormat code = format;
	code.merge(codeCharFormat());

	const QTextCursor cursor = edit->textCursor();
	if (!cursor.hasSelection()) {
		edit->mergeCurrentCharFormat(isCodeFormat(edit->currentCharFormat()) ? code : format);
		return;
	}

	struct Run { int start; int end; bool code; };
	QList<Run> runs;
	const int start = cursor.selectionStart();
	const int end = cursor.selectionEnd();
	QTextDocument *document = edit->document();
	for (QTextBlock block = document->findBlock(start); block.isValid() && block.position() < end; block = block.next()) {
		for (QTextBlock::iterator it = block.begin(); !it.atEnd(); ++it) {
			const QTextFragment fragment = it.fragment();
			const int from = qMax(start, fragment.position());
			const int to = qMin(end, fragment.position() + fragment.length());
			if (from < to)
				runs << Run{from, to, isCodeFormat(fragment.charFormat())};
		}
	}

	QTextCursor run(document);
	run.beginEditBlock();
	foreach (const Run &r, runs) {
		run.setPosition(r.start);
		run.setPosition(r.end, QTextCursor::KeepAnchor);
		run.mergeCharFormat(r.code ? code : format);
	}
	run.endEditBlock();
}

/* Turns the lines the cursor covers into a code block (on) or back into text (off), and gives their text the
 * character format given. A code block is lines that do not wrap: Qt writes each of them as a <pre>, which every
 * receiver, old ones included, draws in a fixed-width font with its spaces kept. */
static void setCodeBlock(const QTextCursor &cursor, bool on, const QTextCharFormat &textFormat)
{
	QTextDocument *document = cursor.document();
	const QTextBlock last = document->findBlock(cursor.selectionEnd());
	for (QTextBlock block = document->findBlock(cursor.selectionStart()); block.isValid(); block = block.next()) {
		if (on) {
			if (QTextList *list = block.textList())
				list->remove(block);
		}
		QTextBlockFormat blockFormat = block.blockFormat();
		blockFormat.setNonBreakableLines(on);
		if (on) {
			blockFormat.setTopMargin(0);
			blockFormat.setBottomMargin(0);
			blockFormat.setIndent(0);
#ifdef RS_CHAT_MARKDOWN
			blockFormat.clearProperty(QTextFormat::BlockCodeFence);
			blockFormat.clearProperty(QTextFormat::BlockCodeLanguage);
#endif
		}
		QTextCursor line(block);
		line.setBlockFormat(blockFormat);
		line.mergeBlockCharFormat(textFormat);
		line.movePosition(QTextCursor::EndOfBlock, QTextCursor::KeepAnchor);
		line.mergeCharFormat(textFormat);
		if (block == last)
			break;
	}
}

/* The HTML the chat input is sent as. Qt writes inline code as a span in the code font family; a receiver with
 * "custom fonts" off removes font families, so each such span outside a code block also goes in a <tt>, which
 * every receiver draws in a fixed-width font (the lines of a code block are in a <pre> already). */
static void chatInputHtml(QTextEdit *edit, QString &text, unsigned int flag = 0)
{
	bool inlineCode = false;
	for (QTextBlock block = edit->document()->begin(); block.isValid() && !inlineCode; block = block.next()) {
		if (block.blockFormat().nonBreakableLines())
			continue;
		for (QTextBlock::iterator it = block.begin(); !it.atEnd(); ++it) {
			if (isCodeFormat(it.fragment().charFormat())) {
				inlineCode = true;
				break;
			}
		}
	}
	if (!inlineCode) {
		RsHtml::optimizeHtml(edit, text, flag);
		return;
	}

	const QString html = edit->toHtml();
	static const QRegularExpression codeSpan("<span style=\"[^\"]*font-family:'" + CODE_FONT_FAMILY + "'[^\"]*\">.*?</span>",
	                                         QRegularExpression::DotMatchesEverythingOption);
	text.clear();
	int done = 0;
	QRegularExpressionMatchIterator it = codeSpan.globalMatch(html);
	while (it.hasNext()) {
		const QRegularExpressionMatch match = it.next();
		const int pre = html.lastIndexOf("<pre", match.capturedStart());
		if (pre >= 0 && html.lastIndexOf("</pre>", match.capturedStart()) < pre)
			continue;
		text += html.mid(done, match.capturedStart() - done) + "<tt>" + match.captured() + "</tt>";
		done = match.capturedEnd();
	}
	text += html.mid(done);
	RsHtml::optimizeHtml(text, flag);
}

/* The colour of the chat toolbar icons, read from the font button's icon. The formatting icons are drawn in it, so they
 * match the icon set whatever its colour. */
static QColor chatIconColor()
{
	static QColor color;
	if (!color.isValid()) {
		const QImage image = QImage(":/icons/png/font.png").convertToFormat(QImage::Format_ARGB32);
		for (int y = 0; y < image.height() && !color.isValid(); ++y)
			for (int x = 0; x < image.width(); ++x)
				if (qAlpha(image.pixel(x, y)) == 255) {
					color = QColor(image.pixel(x, y));
					break;
				}
		if (!color.isValid())
			color = QColor(0x03, 0x9b, 0xd5);
	}
	return color;
}

// Draws the shape of the glyph in the given colour, centred in the rectangle, its aspect ratio kept.
static void drawGlyph(QPainter &painter, const QRectF &rect, const QImage &glyph, const QColor &color)
{
	QImage tinted = glyph.convertToFormat(QImage::Format_ARGB32_Premultiplied);
	QPainter tint(&tinted);
	tint.setCompositionMode(QPainter::CompositionMode_SourceIn);
	tint.fillRect(tinted.rect(), color);
	tint.end();
	const QSizeF size = QSizeF(tinted.size()).scaled(rect.size(), Qt::KeepAspectRatio);
	painter.drawImage(QRectF(rect.center() - QPointF(size.width() / 2, size.height() / 2), size), tinted);
}

/* The icon of a formatting button, as wide as its glyph needs: the glyph in the colour of the chat icons; checked, the
 * glyph in white on a rounded square of that colour, which shows the state with every style. */
static QIcon formatIcon(const QImage &glyph)
{
	const QColor color = chatIconColor();
	const int height = 128;
	const int width = glyph.height() > 0 ? qMax(height, height * glyph.width() / glyph.height()) : height;
	const QRectF glyphRect = QRectF(0, 0, width, height).adjusted(16, 16, -16, -16);

	QPixmap off(width, height);
	off.fill(Qt::transparent);
	QPainter painter(&off);
	painter.setRenderHints(QPainter::Antialiasing | QPainter::SmoothPixmapTransform);
	drawGlyph(painter, glyphRect, glyph, color);
	painter.end();

	QPixmap on(width, height);
	on.fill(Qt::transparent);
	painter.begin(&on);
	painter.setRenderHints(QPainter::Antialiasing | QPainter::SmoothPixmapTransform);
	painter.setPen(Qt::NoPen);
	painter.setBrush(color);
	painter.drawRoundedRect(QRectF(0, 0, width, height).adjusted(2, 2, -2, -2), 22, 22);
	drawGlyph(painter, glyphRect, glyph, Qt::white);
	painter.end();

	// Disabled: the same, faint. The pixmap Qt makes from the palette is light on a dark style sheet.
	auto faint = [](const QPixmap &pixmap) {
		QPixmap result(pixmap.size());
		result.fill(Qt::transparent);
		QPainter faintPainter(&result);
		faintPainter.setOpacity(0.35);
		faintPainter.drawPixmap(0, 0, pixmap);
		faintPainter.end();
		return result;
	};

	QIcon icon;
	icon.addPixmap(off, QIcon::Normal, QIcon::Off);
	icon.addPixmap(on, QIcon::Normal, QIcon::On);
	icon.addPixmap(faint(off), QIcon::Disabled, QIcon::Off);
	icon.addPixmap(faint(on), QIcon::Disabled, QIcon::On);
	return icon;
}

// The glyph of "Code block": the code glyph in a frame.
static QImage codeBlockGlyph(const QImage &code)
{
	QImage image(128, 128, QImage::Format_ARGB32_Premultiplied);
	image.fill(Qt::transparent);
	QPainter painter(&image);
	painter.setRenderHints(QPainter::Antialiasing | QPainter::SmoothPixmapTransform);
	painter.setPen(QPen(Qt::black, 10));
	painter.drawRoundedRect(QRectF(5, 5, 118, 118), 20, 20);
	painter.drawImage(QRectF(26, 26, 76, 76), code);
	painter.end();
	return image;
}

// The icon of the button that shows the formatting toolbar: "Aa" over a bar, in the colour of the chat icons.
static QIcon formatBarToggleIcon()
{
	QPixmap pixmap(128, 128);
	pixmap.fill(Qt::transparent);
	QPainter painter(&pixmap);
	painter.setRenderHints(QPainter::Antialiasing | QPainter::TextAntialiasing);
	QFont font = painter.font();
	font.setBold(true);
	font.setPixelSize(92);
	const qreal textWidth = QFontMetricsF(font).horizontalAdvance("Aa");
	if (textWidth > 120)
		font.setPixelSize(int(92 * 120 / textWidth));
	painter.setFont(font);
	painter.setPen(chatIconColor());
	painter.drawText(QRectF(0, 0, 128, 104), Qt::AlignCenter, "Aa");
	painter.fillRect(QRectF(10, 108, 108, 14), chatIconColor());
	painter.end();
	return QIcon(pixmap);
}

/*****
 * #define CHAT_DEBUG 1
 *****/

ChatWidget::ChatWidget(QWidget *parent)
  : QWidget(parent)
  , completionPosition(0), newMessages(false), typing(false), peerStatus(RsStatusValue::RS_STATUS_OFFLINE)
  , sendingBlocked(false), useCMark(false)
  , lastStatusSendTime(0)
  , firstShow(true), inChatCharFormatChanged(false), firstSearch(true), mViewAtBottom(true)
  , lastUpdateCursorPos(0), lastUpdateCursorEnd(0)
  , completer(NULL), imBrowser(NULL), notify(NULL)
  , ui(new Ui::ChatWidget)
{
	resolveCodeFontFamily();
	ui->setupUi(this);

	int iconHeight = QFontMetricsF(font()).height();
	double fmm = iconHeight > FMM_THRESHOLD ? FMM : FMM_SMALLER;
	iconHeight *= fmm;
	QSize iconSize = QSize(iconHeight, iconHeight);
	//int butt_size(iconSize.height() + fmm);
	//QSize buttonSize = QSize(butt_size, butt_size);

	lastMsgDate = QDate::currentDate();

	//Resize Tool buttons
	//ui->emoteiconButton->setFixedSize(buttonSize);
	ui->emoteiconButton->setIconSize(iconSize);
	//ui->stickerButton->setFixedSize(buttonSize);
	ui->stickerButton->setIconSize(iconSize);
	//ui->attachPictureButton->setFixedSize(buttonSize);
	ui->attachPictureButton->setIconSize(iconSize);
	//ui->addFileButton->setFixedSize(buttonSize);
	ui->addFileButton->setIconSize(iconSize);
	//ui->pushtoolsButton->setFixedSize(buttonSize);
	ui->pushtoolsButton->setIconSize(iconSize);
	//ui->notifyButton->setFixedSize(buttonSize);
	ui->notifyButton->setIconSize(iconSize);
	//ui->markButton->setFixedSize(buttonSize);
	ui->markButton->setIconSize(iconSize);
	ui->leSearch->setFixedHeight(iconHeight);
	ui->searchBefore->setFixedHeight(iconHeight);
	ui->searchAfter->setFixedHeight(iconHeight);
	//ui->searchButton->setFixedSize(buttonSize);
	ui->searchButton->setIconSize(iconSize);
	//ui->sendButton->setFixedHeight(iconHeight);
	ui->sendButton->setIconSize(iconSize);
	ui->typingLabel->setMaximumHeight(QFontMetricsF(font()).height()*1.2);
	ui->fontcolorButton->setIconSize(iconSize);

	//Initialize search
	iCharToStartSearch=Settings->getChatSearchCharToStartSearch();
	bFindCaseSensitively=Settings->getChatSearchCaseSensitively();
	bFindWholeWords=Settings->getChatSearchWholeWords();
	bMoveToCursor=Settings->getChatSearchMoveToCursor();
	bSearchWithoutLimit=Settings->getChatSearchSearchWithoutLimit();
	uiMaxSearchLimitColor=Settings->getChatSearchMaxSearchLimitColor();
	cFoundColor=Settings->getChatSearchFoundColor();

	ui->actionSearchWithoutLimit->setText(tr("Don't stop to color after")+" "+QString::number(uiMaxSearchLimitColor)+" "+tr("items found (need more CPU)"));

	ui->markButton->setVisible(false);
	ui->leSearch->setVisible(false);
	ui->searchBefore->setVisible(false);
	ui->searchBefore->setToolTip(tr("<b>Find Previous </b><br/><i>Ctrl+Shift+G</i>"));
	ui->searchAfter->setVisible(false);
	ui->searchAfter->setToolTip(tr("<b>Find Next </b><br/><i>Ctrl+G</i>"));
	ui->searchButton->setCheckable(true);
	ui->searchButton->setChecked(false);
	ui->searchButton->setToolTip(tr("<b>Find </b><br/><i>Ctrl+F</i>"));
	ui->leSearch->installEventFilter(this);

	connect(ui->actionFindCaseSensitively, SIGNAL(triggered()), this, SLOT(toogle_FindCaseSensitively()));
	connect(ui->actionFindWholeWords, SIGNAL(triggered()), this, SLOT(toogle_FindWholeWords()));
	connect(ui->actionMoveToCursor, SIGNAL(triggered()), this, SLOT(toogle_MoveToCursor()));
	connect(ui->actionSearchWithoutLimit, SIGNAL(triggered()), this, SLOT(toogle_SeachWithoutLimit()));
	connect(ui->searchButton, SIGNAL(customContextMenuRequested(QPoint)), this, SLOT(contextMenuSearchButton(QPoint)));

	ui->notifyButton->setVisible(false);

	ui->markButton->setToolTip(tr("<b>Mark this selected text</b><br><i>Ctrl+M</i>"));

	connect(ui->emoteiconButton, SIGNAL(clicked()), this, SLOT(smileyWidget()));
	connect(ui->stickerButton, SIGNAL(clicked()), this, SLOT(stickerWidget()));
	connect(ui->attachPictureButton, SIGNAL(clicked()), this, SLOT(addExtraPicture()));
	connect(ui->addFileButton, SIGNAL(clicked()), this , SLOT(addExtraFile()));
	connect(ui->sendButton, SIGNAL(clicked()), this, SLOT(sendChat()));
	connect(ui->textBrowser->verticalScrollBar(), SIGNAL(valueChanged(int)), this, SLOT(checkVisibleAnchors()), Qt::QueuedConnection);

	connect(ui->actionSaveChatHistory, SIGNAL(triggered()), this, SLOT(fileSaveAs()));
	connect(ui->actionClearChatHistory, SIGNAL(triggered()), this, SLOT(clearChatHistory()));
	connect(ui->actionDeleteChatHistory, SIGNAL(triggered()), this, SLOT(deleteChatHistory()));
	connect(ui->actionMessageHistory, SIGNAL(triggered()), this, SLOT(messageHistory()));
	connect(ui->actionChooseFont, SIGNAL(triggered()), this, SLOT(chooseFont()));
	connect(ui->actionChooseColor, SIGNAL(triggered()), this, SLOT(chooseColor()));
	connect(ui->actionResetFont, SIGNAL(triggered()), this, SLOT(resetFont()));
	connect(ui->actionQuote, SIGNAL(triggered()), this, SLOT(quote()));
	connect(ui->actionDropPlacemark, SIGNAL(triggered()), this, SLOT(dropPlacemark()));
	connect(ui->actionImport_sticker, SIGNAL(triggered()), this, SLOT(saveSticker()));
	connect(ui->actionShow_Hidden_Images, SIGNAL(triggered()), ui->textBrowser, SLOT(showImages()));
	ui->actionShow_Hidden_Images->setIcon(ui->textBrowser->getBlockedImage());

	connect(ui->hashBox, SIGNAL(fileHashingFinished(QList<HashedFile>)), this, SLOT(fileHashingFinished(QList<HashedFile>)));

    mEventHandlerId_friends = 0;

    rsEvents->registerEventsHandler( [this](std::shared_ptr<const RsEvent> e)
    {
        RsQThreadUtils::postToObject([=](){
            auto fe = dynamic_cast<const RsFriendListEvent*>(e.get());

            if(!fe)
                return;

            switch(fe->mEventCode)
            {
            case RsFriendListEventCode::NODE_STATUS_CHANGED: updateStatus(ChatId(fe->mSslId),fe->mStatus);
                break;

            case RsFriendListEventCode::NODE_STATE_STRING_CHANGED: updatePeersCustomStateString(ChatId(fe->mSslId),QString::fromUtf8(fe->mStateString.c_str()));
                break;

            default:
                break;
            }

        }, this );
    },mEventHandlerId_friends,RsEventType::FRIEND_LIST);

	connect(RsGUIEventManager::getInstance(), SIGNAL(chatFontChanged()), this, SLOT(resetFonts()));

	connect(ui->textBrowser, SIGNAL(customContextMenuRequested(QPoint)), this, SLOT(contextMenuTextBrowser(QPoint)));

	// A view at the bottom stays there when its area changes size (a plugin bar
	// or video view, an info frame showing up), not only when a message is
	// appended: QTextBrowser::append() follows the bottom only if the view is
	// still at the bottom, and a smaller area had already pushed it up.
	QScrollBar *textBrowserScrollBar = ui->textBrowser->verticalScrollBar();
	connect(textBrowserScrollBar, &QScrollBar::valueChanged, this, [this, textBrowserScrollBar](int value) {
		mViewAtBottom = (value == textBrowserScrollBar->maximum()); });
	connect(textBrowserScrollBar, &QScrollBar::rangeChanged, this, [this, textBrowserScrollBar](int, int max) {
		if (mViewAtBottom) textBrowserScrollBar->setValue(max); });

	//connect(ui->chatTextEdit, SIGNAL(customContextMenuRequested(QPoint)), this, SLOT(contextMenu(QPoint)));
	// reset text and color after removing all characters from the QTextEdit and after calling QTextEdit::clear.
	// Queued: QTextEdit::clear() emits this signal from inside QTextDocument::clear(), and changing the
	// edit's cursor at that point drops it from the document's cursor list (Qt >= 6.11.2): the cursor then
	// reads the freed document when the widget is destroyed.
	connect(ui->chatTextEdit, &QTextEdit::currentCharFormatChanged, this, &ChatWidget::chatCharFormatChanged, Qt::QueuedConnection);
	connect(ui->chatTextEdit, SIGNAL(textChanged()), this, SLOT(updateLenOfChatTextEdit()));

	ui->info_Frame->setVisible(false);
	ui->statusMessageLabel->hide();

	setAcceptDrops(true);
	ui->chatTextEdit->setAcceptDrops(false);
	ui->hashBox->setDropWidget(this);
	ui->hashBox->setAutoHide(true);

	QMenu *fontmenu = new QMenu();
	fontmenu->addAction(ui->actionChooseFont);
	fontmenu->addAction(ui->actionChooseColor);
	fontmenu->addAction(ui->actionResetFont);
	fontmenu->addAction(ui->actionNoEmbed);
	fontmenu->addAction(ui->actionSendAsPlainText);
	#ifdef USE_CMARK
	fontmenu->addAction(ui->actionSend_as_CommonMark);
	#endif
	ui->fontcolorButton->setMenu(fontmenu);

	QMenu *menu = new QMenu();
	menu->addAction(ui->actionMessageHistory);
	menu->addSeparator();
	menu->addAction(ui->actionSaveChatHistory);
	menu->addAction(ui->actionClearChatHistory);
	menu->addAction(ui->actionDeleteChatHistory);

	ui->pushtoolsButton->setMenu(menu);

	ui->actionSendAsPlainText->setChecked(Settings->getChatSendAsPlainTextByDef());
	ui->chatTextEdit->setOnlyPlainText(ui->actionSendAsPlainText->isChecked());
	connect(ui->actionSendAsPlainText, SIGNAL(toggled(bool)), ui->chatTextEdit, SLOT(setOnlyPlainText(bool)) );

	setupFormatBar(iconSize);

#ifdef USE_CMARK
	connect(ui->actionSend_as_CommonMark, SIGNAL(toggled(bool)), this, SLOT(setUseCMark(bool)) );
	connect(ui->chatTextEdit, SIGNAL(textChanged()), this, SLOT(updateCMPreview()) );
#endif
	ui->cmPreview->setVisible(false);

	ui->textBrowser->resetImagesStatus(Settings->getChatLoadEmbeddedImages());
	ui->textBrowser->installEventFilter(this);
	ui->textBrowser->viewport()->installEventFilter(this);
	ui->chatTextEdit->installEventFilter(this);
	// Text pasted from elsewhere keeps its colours, made readable with the same minimum
	// contrast as the messages shown, and does not leave its format at the cursor once deleted.
	ui->chatTextEdit->setPastedColorsContrast([]() { return Settings->valueFromGroup("Chat", "MinimumContrast", 4.5).toDouble(); });
	//ui->textBrowser->setMouseTracking(true);
	//ui->chatTextEdit->setMouseTracking(true);

#if QT_VERSION < 0x040700
	// embedded images are not supported before QT 4.7.0
	ui->attachPictureButton->setVisible(false);
#endif

	resetStatusBar();

    completer = new QCompleter(this);
    //completer->setModel(modelFromPeers()); //No peers at this point.
    completer->setModelSorting(QCompleter::UnsortedModel);
    completer->setCaseSensitivity(Qt::CaseInsensitive);
    completer->setWrapAround(false);
    ui->chatTextEdit->setCompleter(completer);
    ui->chatTextEdit->setCompleterKeyModifiers(Qt::ControlModifier);
    ui->chatTextEdit->setCompleterKey(Qt::Key_Space);

//#ifdef ENABLE_DISTANT_CHAT_AND_MSGS
//	contextMnu->addSeparator();
//    QAction *action = new QAction(FilesDefs::getIconFromQtResourcePath(":/images/pasterslink.png"), tr("Paste/Create private chat or Message link..."), this);
//    connect(action, SIGNAL(triggered()), this, SLOT(pasteCreateMsgLink()));
//    ui->chatTextEdit->addContextMenuAction(action);
//#endif
}

ChatWidget::~ChatWidget()
{
	processSettings(false);
    rsEvents->unregisterEventsHandler(mEventHandlerId_friends);

	/* Cleanup plugin functions */
	foreach (ChatWidgetHolder *chatWidgetHolder, mChatWidgetHolder) {
		delete(chatWidgetHolder);
	}

	delete ui;
}

void ChatWidget::setDefaultExtraFileFlags(TransferRequestFlags fl)
{
	mDefaultExtraFileFlags = fl ;
	ui->hashBox->setDefaultTransferRequestFlags(fl) ;
}

void ChatWidget::addChatHorizontalWidget(QWidget *w)
{
	ui->pluginsVLayout->addWidget(w) ;
	update() ;
}

void ChatWidget::addChatBarWidget(QWidget *w)
{
	int iconHeight = QFontMetricsF(font()).height();
	double fmm = iconHeight > FMM_THRESHOLD ? FMM : FMM_SMALLER;
	iconHeight *= fmm;
	QSize iconSize = QSize(iconHeight, iconHeight);
	int butt_size(iconSize.height() + fmm);
	QSize buttonSize = QSize(butt_size, butt_size);
	w->setFixedSize(buttonSize);
	ui->pluginButtonFrame->layout()->addWidget(w) ;
}

void ChatWidget::addTitleBarWidget(QWidget *w)
{
	ui->trans_Frame_PluginTitle->layout()->addWidget(w) ;
}

void ChatWidget::addTopBarWidget(QWidget *w)
{
	ui->trans_Frame_PluginTop->layout()->addWidget(w) ;
}

void ChatWidget::hideChatText(bool hidden)
{
	ui->chatTextFrame->setHidden(hidden); ;
}

RSButtonOnText* ChatWidget::getNewButtonOnTextBrowser()
{
	return new RSButtonOnText(ui->textBrowser);
}

RSButtonOnText* ChatWidget::getNewButtonOnTextBrowser(QString text)
{
	return new RSButtonOnText(text, ui->textBrowser);
}


// A history line keeps the name its author had when it was stored, or the author's id when the name was
// not known yet. Lines relayed from a friend's room history have no author id and carry only that text,
// followed by " (relayed)". The current name is shown whenever the identity is known.
QString ChatWidget::gxsHistoryAuthorName(const HistoryMsg &msg)
{
	RsIdentityDetails details;

	if (!msg.peerId.isNull() && rsIdentity->getIdDetails(RsGxsId(msg.peerId), details))
		return QString::fromUtf8(details.mNickname.c_str());

	QString name = QString::fromUtf8(msg.peerName.c_str());

	if (name.isEmpty())
		return QString::fromStdString(msg.peerId.toStdString());

	// Checked before building the id: RsGxsId logs an error for any other text
	static const QRegularExpression storedId("^([0-9a-fA-F]{32})( .*)?$");
	QRegularExpressionMatch match = storedId.match(name);

	if (match.hasMatch() && rsIdentity->getIdDetails(RsGxsId(match.captured(1).toStdString()), details))
		return QString::fromUtf8(details.mNickname.c_str()) + match.captured(2);

	return name;
}

void ChatWidget::init(const ChatId &chat_id, const QString &title)
{
    this->chatId = chat_id;
	this->title = title;

	ui->titleLabel->setText(RsHtml::plainText(title));
	ui->chatTextEdit->setMaxBytes(this->maxMessageSize() - 200);

    RsPeerId ownId = rsPeers->getOwnId();
	setName(QString::fromUtf8(rsPeers->getPeerName(ownId).c_str()));

    if(chatId.isPeerId() || chatId.isDistantChatId())
        chatStyle.setStyleFromSettings(ChatStyle::TYPE_PRIVATE);
    if(chatId.isBroadcast() || chatId.isLobbyId())
        chatStyle.setStyleFromSettings(ChatStyle::TYPE_PUBLIC);

    currentColor.setNamedColor(PeerSettings->getPrivateChatColor(chatId));
    currentFont.fromString(PeerSettings->getPrivateChatFont(chatId));

	colorChanged();
	setColorAndFont(true);

	// load style
    PeerSettings->getStyle(chatId, "ChatWidget", style);

	/* Add plugin functions */
	int pluginCount = rsPlugins->nbPlugins();
	for (int i = 0; i < pluginCount; ++i) {
		RsPlugin *plugin = rsPlugins->plugin(i);
		if (plugin) {
			ChatWidgetHolder *chatWidgetHolder = plugin->qt_get_chat_widget_holder(this);
			if (chatWidgetHolder) {
				mChatWidgetHolder.push_back(chatWidgetHolder);
			}
		}
	}

    uint32_t hist_chat_type = 0xFFFF; // a value larger than the biggest RS_HISTORY_TYPE_* value
	int messageCount=0;

	if (chatType() == CHATTYPE_LOBBY) {
		hist_chat_type = RS_HISTORY_TYPE_LOBBY;
		messageCount = Settings->getLobbyChatHistoryCount();

		ui->statusLabel->hide();

		updateTitle();
    } else if (chatType() == CHATTYPE_PRIVATE){
		hist_chat_type = RS_HISTORY_TYPE_PRIVATE ;
		messageCount = Settings->getPrivateChatHistoryCount();

		// initialize first status
		StatusInfo peerStatusInfo;
		// No check of return value. Non existing status info is handled as offline.
        rsStatus->getStatus(chatId.toPeerId(), peerStatusInfo);
        updateStatus(chatId, peerStatusInfo.status);

		// initialize first custom state string
        QString customStateString = QString::fromUtf8(rsChats->getCustomStateString(chatId.toPeerId()).c_str());
        updatePeersCustomStateString(chatId, customStateString);
    } else if (chatType() == CHATTYPE_DISTANT){
        hist_chat_type = RS_HISTORY_TYPE_DISTANT ;
        messageCount = Settings->getDistantChatHistoryCount();
    } else if(chatId.isBroadcast()){
        hist_chat_type = RS_HISTORY_TYPE_PUBLIC;
        messageCount = Settings->getPublicChatHistoryCount();

        ui->headerBFrame->setVisible(false);
    }

	// The history lines go to mHeldChatMsgs (addChatMsg()) and are drawn by drawHeldChatMsgs()
	mHoldChatMsgs = true;

	if (rsHistory->getEnable(hist_chat_type))
	{
		// get chat messages from history
		std::list<HistoryMsg> historyMsgs;

		if (messageCount > 0)
		{
			rsHistory->getMessages(chatId, historyMsgs, messageCount);

			std::list<HistoryMsg>::iterator historyIt;
			for (historyIt = historyMsgs.begin(); historyIt != historyMsgs.end(); ++historyIt)
			{
				// it can happen that a message is first added to the message history
				// and later the gui receives the message through notify
				// avoid this by not adding history entries if their age is < 2secs
				if (time(nullptr) <= historyIt->recvTime+2)
					continue;

				QString name;
				if (chatId.isLobbyId() || chatId.isDistantChatId())
					name = gxsHistoryAuthorName(*historyIt);
				else if (!chatId.isNotSet())
				{
					RsIdentityDetails details;

					if (rsIdentity->getIdDetails(RsGxsId(historyIt->peerId), details))
						name = QString::fromUtf8(details.mNickname.c_str());
					else if(!historyIt->peerName.empty())
						name = QString::fromUtf8(historyIt->peerName.c_str());
					else
						name = QString::fromUtf8(historyIt->peerId.toStdString().c_str());
				} else {
					name = QString::fromUtf8(historyIt->peerId.toStdString().c_str());
				}

				addChatMsg(historyIt->incoming, name, RsGxsId(historyIt->peerId.toStdString().c_str()), DateTime::DateTimeFromTime_t(historyIt->sendTime), DateTime::DateTimeFromTime_t(historyIt->recvTime), QString::fromUtf8(historyIt->message.c_str()), MSGTYPE_HISTORY);
			}
		}
	}

	mHoldChatMsgs = false;
	drawHeldChatMsgs();

	processSettings(true);
}

void ChatWidget::drawHeldChatMsgs()
{
	// Lines until the batch took 50 ms, one at least: a line costs from under a ms to tens of ms (links, long
	// messages, smileys), and the whole history of a window in one event can keep the GUI frozen most of a second.
	QElapsedTimer batchClock;
	batchClock.start();

	while (!mHeldChatMsgs.empty())
	{
		const std::function<void()> draw = std::move(mHeldChatMsgs.front());
		mHeldChatMsgs.pop_front();

		mDrawingHeldChatMsg = true;
		draw();
		mDrawingHeldChatMsg = false;

		if (batchClock.elapsed() >= 50)
			break;
	}

	if (!mHeldChatMsgs.empty())
		QTimer::singleShot(0, this, SLOT(drawHeldChatMsgs()));
}

ChatId ChatWidget::getChatId()
{
    return chatId;
}

ChatWidget::ChatType ChatWidget::chatType()
{
    // transformation from ChatId::Type to ChatWidget::ChatType
    // we don't use the type in ChatId directly, because of historic reasons
    // ChatWidget::ChatType existed before ChatId::Type was introduced
    // TODO: check if can change all code to use the type in ChatId directly
    // but maybe it is good to have separate types in libretroshare and gui
    if(chatId.isPeerId())
        return CHATTYPE_PRIVATE;
    if(chatId.isDistantChatId())
        return CHATTYPE_DISTANT;
    if(chatId.isLobbyId())
        return CHATTYPE_LOBBY;

    return CHATTYPE_UNKNOWN;
}

void ChatWidget::blockSending(QString msg)
{
#ifndef RS_ASYNC_CHAT
//	sendingBlocked = true;
//	ui->sendButton->setEnabled(false);
//	ui->stickerButton->setEnabled(false);
#endif
	ui->sendButton->setToolTip(msg);
}

void ChatWidget::unblockSending()
{
    sendingBlocked = false;
	ui->stickerButton->setEnabled(true);
    updateLenOfChatTextEdit();
}

void ChatWidget::processSettings(bool load)
{
	Settings->beginGroup(QString("ChatWidget"));

	if (load) {
		// load settings

		// state of splitter
		ui->chatVSplitter->restoreState(Settings->value("ChatSplitter").toByteArray());
	} else {
		shrinkChatTextEdit(false);
		// save settings

		// state of splitter
		Settings->setValue("ChatSplitter", ui->chatVSplitter->saveState());
	}

	Settings->endGroup();
}

uint32_t ChatWidget::maxMessageSize()
{
	uint32_t maxMessageSize = 0;
	switch (chatType()) {
	case CHATTYPE_UNKNOWN:
		break;
	case CHATTYPE_PRIVATE:
        maxMessageSize = rsChats->getMaxMessageSecuritySize(RS_CHAT_TYPE_PRIVATE);
		break;
	case CHATTYPE_LOBBY:
        maxMessageSize = rsChats->getMaxMessageSecuritySize(RS_CHAT_TYPE_LOBBY);
		break;
	case CHATTYPE_DISTANT:
        maxMessageSize = rsChats->getMaxMessageSecuritySize(RS_CHAT_TYPE_DISTANT);
		break;
	}
	return maxMessageSize;
}

bool ChatWidget::eventFilter(QObject *obj, QEvent *event)
{
	//QEvent::Type type = event->type();
	if (obj == ui->textBrowser || obj == ui->textBrowser->viewport()
	    || obj == ui->leSearch || obj == ui->chatTextEdit) {
		if (event->type() == QEvent::KeyPress) {

			QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
			if (keyEvent) {
				if (keyEvent->key() == Qt::Key_F && keyEvent->modifiers() == Qt::ControlModifier)
				{
					bool bTextselected=false;
					if (obj == ui->textBrowser )
					{
						if (ui->textBrowser->textCursor().selectedText().length()>0)
						{
							ui->leSearch->setText(ui->textBrowser->textCursor().selectedText());
							bTextselected=true;
						}
					}
					if (obj == ui->chatTextEdit)
					{
						if (ui->chatTextEdit->textCursor().selectedText().length()>0)
						{
							ui->leSearch->setText(ui->chatTextEdit->textCursor().selectedText());
							bTextselected=true;
						}
					}
					ui->searchButton->setChecked(!ui->searchButton->isChecked() || bTextselected);
					ui->leSearch->setVisible(bTextselected);//To discard re-selection of text
					on_searchButton_clicked(ui->searchButton->isChecked());
					return true; // eat event
				}
				if (keyEvent->key() == Qt::Key_G && keyEvent->modifiers() == Qt::ControlModifier)
				{
					if (ui->searchAfter->isVisible())
						on_searchAfter_clicked();
					return true; // eat event
				}
				if (keyEvent->key() == Qt::Key_G && keyEvent->modifiers() == (Qt::ControlModifier | Qt::ShiftModifier))
				{
					if (ui->searchBefore->isVisible())
						on_searchBefore_clicked();
					return true; // eat event
				}

			}
		}

	}

    if (obj == ui->textBrowser) {
        if (event->type() == QEvent::KeyPress) {

            QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
            if (keyEvent) {
                if (keyEvent->key() == Qt::Key_Delete) {
					// Delete key pressed
					if (ui->textBrowser->textCursor().selectedText().length() > 0) {
						if (notify && chatType() == CHATTYPE_LOBBY) {
							QRegExp rx("<a name=\"(.*)\"",Qt::CaseSensitive, QRegExp::RegExp2);
							rx.setMinimal(true);
							QString sel=ui->textBrowser->textCursor().selection().toHtml();
							QStringList anchors;
							int pos=0;
							while ((pos = rx.indexIn(sel,pos)) != -1) {
								anchors << rx.cap(1);
								pos += rx.matchedLength();
							}

							for (QStringList::iterator it=anchors.begin();it!=anchors.end();++it) {
								notify->chatLobbyCleared(chatId.toLobbyId(), *it);
							}

						}
                        ui->textBrowser->textCursor().deleteChar();

                }
				}

				if (keyEvent->key() == Qt::Key_M && keyEvent->modifiers() == Qt::ControlModifier)
				{
					on_markButton_clicked(!ui->markButton->isChecked());
				}
            }
        }

		if (event->type() == QEvent::ToolTip)	{
			QHelpEvent* helpEvent = static_cast<QHelpEvent*>(event);
			QString toolTipText = ui->textBrowser->anchorForPosition(helpEvent->pos());
			if (toolTipText.isEmpty() && !ui->textBrowser->getShowImages()){
				QString imageStr;
				if (ImageUtil::checkImage(ui->textBrowser, helpEvent->pos(), imageStr)) {
					toolTipText = imageStr;
				}
			} else if (toolTipText.startsWith(PERSONID)){
				toolTipText = toolTipText.replace(PERSONID, tr("Person id: ") );
				toolTipText = toolTipText.append(tr("\nDouble click on it to add his name on text writer.") );
			}
			if (!toolTipText.isEmpty()){
				QToolTip::showText(helpEvent->globalPos(), toolTipText);
				return true;
			} else {
				QToolTip::hideText();
			}
		}

	} else if (obj == ui->chatTextEdit) {
		if (chatType() == CHATTYPE_LOBBY) {
		    #define EVENT_IS(q_event) (event->type() == QEvent::q_event)
			if (EVENT_IS(FocusIn)) {
				if (was_shrinked) {
					shrinkChatTextEdit(false);
				}
			}
			#undef EVENT_IS
		}

		if (event->type() == QEvent::KeyPress) {

			QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
			if (keyEvent) {
				if (!keyEvent->text().isEmpty()) {
					updateStatusTyping();
				}

				if (chatType() == CHATTYPE_LOBBY) {
					if (keyEvent->key() == Qt::Key_Tab) {
						completeNickname((bool)(keyEvent->modifiers() & Qt::ShiftModifier));
						return true; // eat event
					}
					else {
						completionWord.clear();
					}
					if ((keyEvent->modifiers() & ui->chatTextEdit->getCompleterKeyModifiers()) && keyEvent->key() == ui->chatTextEdit->getCompleterKey()) {
						completer->setModel(modelFromPeers());
					}
					if (keyEvent->text()=="@") {
						ui->chatTextEdit->forceCompleterShowNextKeyEvent("@");
						completer->setModel(modelFromPeers());
					}
				}
				if (keyEvent->key() == Qt::Key_Enter || keyEvent->key() == Qt::Key_Return) {
					// Enter pressed
					if (Settings->getChatSendMessageWithCtrlReturn()) {
						if (keyEvent->modifiers() & Qt::ControlModifier) {
							// send message with Ctrl+Enter
							sendChat();
							return true; // eat event
						}
					} else {
						if ((keyEvent->modifiers() & Qt::ControlModifier) || (keyEvent->modifiers() & Qt::ShiftModifier)){
							// insert return
							ui->chatTextEdit->textCursor().insertText("\n");
						} else {
							// send message with Enter
							sendChat();
						}
						return true; // eat event
					}
				}
			}
		}
		if (event->type() == QEvent::StyleChange)
		{
			QString colorName = currentColor.name();
			qreal desiredContrast = Settings->valueFromGroup("Chat", "MinimumContrast", 4.5).toDouble();
			QColor backgroundColor = ui->chatTextEdit->palette().base().color();
			RsHtml::findBestColor(colorName, backgroundColor, desiredContrast);

			currentColor = QColor(colorName);
			ui->chatTextEdit->setTextColor(currentColor);
			colorChanged();
		}
	} else if (obj == ui->leSearch) {
		if (event->type() == QEvent::KeyPress) {

			QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
			if (keyEvent) {
				QString qsTextToFind=ui->leSearch->text();
				if (keyEvent->key()==Qt::Key_Backspace) {
					qsTextToFind=qsTextToFind.left(qsTextToFind.length()-1);// "\010"
				} else if (keyEvent->key()==Qt::Key_Tab) { // "\011"
				} else if (keyEvent->key()==Qt::Key_Return) { // "\015"
				} else if (keyEvent->text().length()==1)
					qsTextToFind+=keyEvent->text();
				if (((qsTextToFind.length()>=iCharToStartSearch) || (keyEvent->key()==Qt::Key_Return)) && (keyEvent->text().length()>0))
				{

					findText(qsTextToFind);
				} else {
					ui->leSearch->setPalette(qpSave_leSearch);
				}
			}
		}
	} else if (obj == ui->textBrowser->viewport()) {
		if (event->type() == QEvent::MouseButtonDblClick)	{

			QMouseEvent* mouseEvent = static_cast<QMouseEvent*>(event);
			QString anchor = ui->textBrowser->anchorForPosition(mouseEvent->pos());
			if (!anchor.isEmpty()){
				if (anchor.startsWith(PERSONID)){
					QString strId = anchor.replace(PERSONID,"");
					if (strId.contains(" "))
						strId.truncate(strId.indexOf(" "));

					RsGxsId mId = RsGxsId(strId.toStdString());
					if(!mId.isNull()) {
						RsIdentityDetails details;
						if (rsIdentity->getIdDetails(mId, details)){
							QString text = QString("@").append(GxsIdDetails::getName(details)).append(" ");
							ui->chatTextEdit->textCursor().insertText(text);
						}
					}
				}

			}

		}
	} else {
			if (event->type() == QEvent::WindowActivate) {
				if (isVisible() && (window() == NULL || window()->isActiveWindow())) {
					newMessages = false;
					emit infoChanged(this);
					flushReadReceipts();
				}
			}
	}
	// pass the event on to the parent class
	return QWidget::eventFilter(obj, event);
}

/**
 * @brief Clear the unread status of the messages currently displayed.
 *
 * Each message carries an anchor holding its timestamp. The blocks of the document
 * are walked and their geometry compared to the viewport, so that only the messages
 * really shown to the user are reported as read. Called on scroll, show and resize.
 */
void ChatWidget::checkVisibleAnchors()
{
	CHATCOUNT_DBG << "CHATCOUNT: check requested, active=" << isActive() << " scroll=" << ui->textBrowser->verticalScrollBar()->value() << std::endl;
	if (notify && chatType() == CHATTYPE_LOBBY && isActive()) {
		QTextDocument *doc = ui->textBrowser->document();
		if (!doc || doc->isEmpty()) return;

		// The layout may not be computed yet, in which case every block reports a null
		// geometry and would look visible. Give up and wait for the next call.
		qreal totalH = doc->documentLayout()->documentSize().height();
		if (totalH <= 0) return;

		int viewH = ui->textBrowser->viewport()->height();
		int vScroll = ui->textBrowser->verticalScrollBar()->value();
		QStringList visibleAnchors;

		QRegExp rx("<a name=\"(.*)\"", Qt::CaseSensitive, QRegExp::RegExp2);
		rx.setMinimal(true);

		// Start at the block shown at the top of the viewport: walking from the
		// beginning of the document made every scroll step O(history size).
		QTextBlock first = ui->textBrowser->cursorForPosition(QPoint(0, 0)).block();
		for (QTextBlock block = first.isValid() ? first : doc->begin(); block.isValid(); block = block.next()) {
			QRectF blockRect = doc->documentLayout()->blockBoundingRect(block);

			// document coordinates -> viewport coordinates
			qreal vTop = blockRect.top() - vScroll;
			qreal vBottom = blockRect.bottom() - vScroll;

			if (vTop > viewH) {
				break;		// below the viewport: the next blocks are lower, stop here
			}

			if (vBottom < 0) {
				continue;	// above the viewport
			}

			// visible block: collect the anchors it contains
			QTextCursor bCursor(block);
			bCursor.select(QTextCursor::BlockUnderCursor);
			QString blockHtml = bCursor.selection().toHtml();

			int pos = 0;
			while ((pos = rx.indexIn(blockHtml, pos)) != -1) {
				QString name = rx.cap(1);
				if (!name.isEmpty()) {
					visibleAnchors << name;
				}
				pos += rx.matchedLength();
			}
		}

		visibleAnchors.removeDuplicates();

		if (!visibleAnchors.isEmpty()){
			CHATCOUNT_DBG << "CHATCOUNT: " << visibleAnchors.size() << " anchors visible in the viewport" << std::endl;
			for (const QString &anchor : visibleAnchors) {
				notify->chatLobbyCleared(chatId.toLobbyId(), anchor);
			}
		}
	}
}

/**
 * @brief Utility function for completeNickname.
 */
static bool caseInsensitiveCompare(QString a, QString b)
{
	return a.toLower() < b.toLower();
}

/**
 * @brief Completes nickname based on previous characters.
 * @param reverse true to list nicknames in reverse alphabetical order.
 */
void ChatWidget::completeNickname(bool reverse)
{
	// Find lobby we belong to
	ChatLobbyInfo lobby;

    if (! rsChats->getChatLobbyInfo(chatId.toLobbyId(),lobby))
		return;

	QTextCursor cursor = ui->chatTextEdit->textCursor();

	// Do nothing if there is a selection
	if (cursor.anchor() != cursor.position())
		return;

	// We want to complete the word typed by the user. This is easy.
	// But also, if there are two participants whose name start with the word
	// the user typed, the first press on <tab> should show the first
	// participant’s name, and the second press on <tab> should show the
	// second participant’s name.

	cursor.beginEditBlock();
	if (!completionWord.isEmpty()) {
		cursor.movePosition(QTextCursor::PreviousCharacter, QTextCursor::KeepAnchor, cursor.position() - completionPosition);
	}
	else {
		cursor.movePosition(QTextCursor::PreviousWord, QTextCursor::KeepAnchor);
		completionPosition = cursor.position();
	}
	if (cursor.selectedText() == ": ") {
		cursor.movePosition(QTextCursor::PreviousWord, QTextCursor::KeepAnchor);
	}
	bool firstWord = (cursor.position() == 0);
	QString word = cursor.selectedText();
	if (word.endsWith(": ")) {
		word.chop(2);
	}

	if (word.length() > 0) {
		// Sort participants list
		std::list<QString> participants;
        RsIdentityDetails details ;

	for (auto it = lobby.gxs_ids.begin(); it != lobby.gxs_ids.end(); ++it)
    {
        if(rsIdentity->getIdDetails(it->first,details))
            participants.push_front(QString::fromUtf8(details.mNickname.c_str()));
        }
		participants.sort(caseInsensitiveCompare);

		// Search for a participant nickname that starts with the previous word
		std::list<QString>::const_iterator it, start, end;
		int delta;
		bool skippedParticipant = false;
		if (reverse) {
			// Note: at the moment reverse completion doesn’t work because
			// shift-tab selects the previous widget
			start = participants.end();
			--start;
			end = participants.begin();
			--end;
			delta = -1;
		}
		else {
			start = participants.begin();
			end = participants.end();
			delta = 1;
		}
		do {
			for (it = start; it != end; (delta == 1) ? ++it : --it) {
				QString participant = *it;
				if (participant.startsWith(word, Qt::CaseInsensitive)) {
					if (!completionWord.isEmpty() && !skippedParticipant) {
						// This participant nicknaem was completed with <tab>;
						// skip it and find the next one that starts with
						// completionWord
						word = completionWord;
						skippedParticipant = true;
						continue;
					}
					skippedParticipant = false;
					cursor.insertText(participant);
					if (firstWord) {
						cursor.insertText(QString(": "));
					}
					break;
				}
			}
		} while (skippedParticipant);
		if (completionWord.isEmpty()) {
			completionWord = word;
		}
	}
	cursor.endEditBlock();
}

QAbstractItemModel *ChatWidget::modelFromPeers()
{
    // Find lobby we belong to
    ChatLobbyInfo lobby ;

    if(! rsChats->getChatLobbyInfo(chatId.toLobbyId(),lobby))
        return new QStringListModel(completer);

#ifndef QT_NO_CURSOR
    QApplication::setOverrideCursor(QCursor(Qt::WaitCursor));
#endif
    // Get participants list
    QStringList participants;

	for (auto it = lobby.gxs_ids.begin(); it != lobby.gxs_ids.end(); ++it)
    {
        RsIdentityDetails details ;
        rsIdentity->getIdDetails(it->first,details) ;

        participants.push_front(QString::fromUtf8(details.mNickname.c_str()));
    }

#ifndef QT_NO_CURSOR
    QApplication::restoreOverrideCursor();
#endif
    return new QStringListModel(participants, completer);
}

void ChatWidget::addToolsAction(QAction *action)
{
	ui->pushtoolsButton->menu()->addAction(action);
}

void ChatWidget::showEvent(QShowEvent */*event*/)
{
	newMessages = false;
	emit infoChanged(this);
	flushReadReceipts();	// shown in an active window, e.g. its tab was picked: what it shows is read
	// if user waded through the jungle of history just let him on
	// own decide whether to continue the journey or start typing
	QScrollBar *scrollbar = ui->textBrowser->verticalScrollBar();
	bool is_scrollbar_at_end = scrollbar->value() == scrollbar->maximum();
	bool is_chat_text_edit_empty = ui->chatTextEdit->toPlainText().isEmpty();
	// show event will not be called on every change of focus
	if (is_scrollbar_at_end || !is_chat_text_edit_empty) {
		if (!firstShow) {
			shrinkChatTextEdit(false);
		}
		focusDialog();
	} else {
		// otherwise, focus will not even be gotten by chat itself
		ui->textBrowser->setFocus();

		if (!firstShow && !was_shrinked) {
			shrinkChatTextEdit(true);
		}
	}
	ChatUserNotify::clearWaitingChat(chatId);

	if (firstShow) {
		// Workaround: now the scroll position is correct calculated
		firstShow = false;
		QScrollBar *scrollbar2 = ui->textBrowser->verticalScrollBar();
		scrollbar2->setValue(scrollbar2->maximum());
	}
	QTimer::singleShot(0, this, SLOT(checkVisibleAnchors()));
}

// Reading a room does not always scroll it: coming back to the window, or a room
// short enough to have no scroll bar, must also mark the visible messages read.
bool ChatWidget::event(QEvent *event)
{
	if (event->type() == QEvent::WindowActivate)
		QTimer::singleShot(0, this, SLOT(checkVisibleAnchors()));

	return QWidget::event(event);
}

void ChatWidget::resizeEvent(QResizeEvent */*event*/)
{
	// it's about resize all chat window, not about chattextedit
	// just unshrink it and do not bother
	if (was_shrinked) {
		shrinkChatTextEdit(false);
	}
	// Workaround: now the scroll position is correct calculated
	QScrollBar *scrollbar = ui->textBrowser->verticalScrollBar();
	scrollbar->setValue(scrollbar->maximum());
	QTimer::singleShot(0, this, SLOT(checkVisibleAnchors()));
}

void ChatWidget::addToParent(QWidget *newParent)
{
	newParent->window()->installEventFilter(this);
}

void ChatWidget::removeFromParent(QWidget *oldParent)
{
	oldParent->window()->removeEventFilter(this);
}

void ChatWidget::focusDialog()
{
	ui->chatTextEdit->setFocus();
}

QWidget* ChatWidget::getTitleBar()
{
	return ui->headerBFrame;
}

QToolButton* ChatWidget::getNotifyButton()
{
	if (ui) if (ui->notifyButton) return ui->notifyButton;
	return NULL;
}

void ChatWidget::setNotify(ChatLobbyUserNotify *clun)
{
	if(clun) notify=clun;
}

void ChatWidget::on_notifyButton_clicked()
{
	if(!notify) return;
	if (chatType() != CHATTYPE_LOBBY) return;

	QMenu* menu = notify->createMenu();
	QIcon icoLobby=(ui->notifyButton->icon());

	notify->makeSubMenu(menu, icoLobby, title, chatId.toLobbyId());
	menu->exec(ui->notifyButton->mapToGlobal(QPoint(0,ui->notifyButton->geometry().height())));
	delete(menu);

}

void ChatWidget::scrollToAnchor(QString anchor)
{
	ui->textBrowser->scrollToAnchor(anchor);
}

void ChatWidget::setWelcomeMessage(QString &text)
{
	ui->textBrowser->setText(text);
}

void ChatWidget::addChatMsg(bool incoming, const QString &name, const QDateTime &sendTime, const QDateTime &recvTime, const QString &message, MsgType chatType, const RsChatMsgRef &msgRef)
{
	addChatMsg(incoming, name, RsGxsId(), sendTime, recvTime, message, chatType, msgRef);
}

void ChatWidget::addChatMsg(bool incoming, const QString &name, const RsGxsId gxsId
                            , const QDateTime &sendTime, const QDateTime &recvTime
                            , const QString &message, MsgType chatType, const RsChatMsgRef &msgRef)
{
	// While the history read by init() is drawn a few lines at a time, a message waits behind it, to stay below it
	if (!mDrawingHeldChatMsg && (mHoldChatMsgs || !mHeldChatMsgs.empty()))
	{
		mHeldChatMsgs.push_back([this, incoming, name, gxsId, sendTime, recvTime, message, chatType, msgRef]()
		        { addChatMsg(incoming, name, gxsId, sendTime, recvTime, message, chatType, msgRef); });
		return;
	}

#ifdef CHAT_DEBUG
	std::cout << "ChatWidget::addChatMsg message : " << message.toStdString() << std::endl;
#endif
	ChatTiming chatTiming("chat widget", message.size());

	unsigned int formatTextFlag = RSHTML_FORMATTEXT_EMBED_LINKS | RSHTML_FORMATTEXT_OPTIMIZE;
	unsigned int formatFlag = 0;

	// An own line is drawn once. A line typed while the friend is offline comes twice from libretroshare: when it is
	// queued (ChatMessage::online false) and when it is sent, once the friend is connected; after a restart of this
	// node the first one is in the history drawn by init().
	if (!incoming && chatType != MSGTYPE_SYSTEM)
	{
		const QString ownLine = QString::number(sendTime.toSecsSinceEpoch()) + QLatin1Char('|') + message;
		if (mOwnLinesShown.contains(ownLine))
			return;
		mOwnLinesShown.insert(ownLine);
	}

    bool addDate = false;
    if (QDate::currentDate()>lastMsgDate)
	 {
		 addDate=true;
    }

	// embed smileys ?
	if (Settings->valueFromGroup(QString("Chat"), QString::fromUtf8("Emoteicons_PrivatChat"), true).toBool()) {
		if (!message.contains("NoEmbed=\"true\""))
			formatTextFlag |= RSHTML_FORMATTEXT_EMBED_SMILEYS;
	}

#ifdef USE_CMARK
	//Use CommonMark
	if (message.contains("CMark=\"true\"")) {
		formatTextFlag |= RSHTML_FORMATTEXT_USE_CMARK;
	}
#endif

	// Always fix colors
	formatTextFlag |= RSHTML_FORMATTEXT_FIX_COLORS;
	qreal desiredContrast = Settings->valueFromGroup("Chat", "MinimumContrast", 4.5).toDouble();
	// The style sheet gives the text browser its colours when it polishes it, at the latest when the window is
	// shown: the history and the lines received before are drawn earlier and must be fixed against the same base.
	ui->textBrowser->ensurePolished();
	QColor backgroundColor = ui->textBrowser->palette().base().color();

	// Remove font name, size, bold, italics?
	if (!Settings->valueFromGroup("Chat", "EnableCustomFonts", true).toBool()) {
		formatTextFlag |= RSHTML_FORMATTEXT_REMOVE_FONT_FAMILY;
	}
	if (!Settings->valueFromGroup("Chat", "EnableCustomFontSize", true).toBool()) {
		formatTextFlag |= RSHTML_FORMATTEXT_REMOVE_FONT_SIZE;
	}
	if (!Settings->valueFromGroup("Chat", "EnableCustomFontColor", true).toBool()) {
		formatTextFlag |= RSHTML_FORMATTEXT_REMOVE_COLOR;
	}
	int desiredMinimumFontSize = Settings->valueFromGroup("Chat", "MinimumFontSize", 10).toInt();
	if (!Settings->valueFromGroup("Chat", "EnableBold", true).toBool()) {
		formatTextFlag |= RSHTML_FORMATTEXT_REMOVE_FONT_WEIGHT;
	}
	if (!Settings->valueFromGroup("Chat", "EnableItalics", true).toBool()) {
		formatTextFlag |= RSHTML_FORMATTEXT_REMOVE_FONT_STYLE;
	}

	ChatStyle::enumFormatMessage type;
	if (chatType == MSGTYPE_OFFLINE) {
		type = ChatStyle::FORMATMSG_OOUTGOING;
	} else if (chatType == MSGTYPE_SYSTEM) {
		type = ChatStyle::FORMATMSG_SYSTEM;
    } else if (chatType == MSGTYPE_HISTORY || addDate) {
        lastMsgDate=QDate::currentDate();
		type = incoming ? ChatStyle::FORMATMSG_HINCOMING : ChatStyle::FORMATMSG_HOUTGOING;
	} else {
		type = incoming ? ChatStyle::FORMATMSG_INCOMING : ChatStyle::FORMATMSG_OUTGOING;
	}

	if (chatType == MSGTYPE_SYSTEM) {
		formatFlag |= CHAT_FORMATMSG_SYSTEM;
	}

	chatTiming.lap("settings");
	QString formattedMessage = RsHtml().formatText(ui->textBrowser->document(), message, formatTextFlag, backgroundColor, desiredContrast, desiredMinimumFontSize);

	if (!incoming && chatType == MSGTYPE_NORMAL && msgRef.id != 0)
		formattedMessage += receiptMarkHtml(msgRef.id);
	QDateTime dtTimestamp=incoming ? sendTime : recvTime;
	QString formatMsg = chatStyle.formatMessage(type, name, dtTimestamp, formattedMessage, formatFlag, backgroundColor);
	/* Same text as the anchor of ChatLobbyUserNotify::chatLobbyNewMessage(), which shows it in its menu */
	QString timeStamp = DateTime::formatDate(dtTimestamp.date()) + " " + DateTime::formatTimeWithSeconds(dtTimestamp.time());

	chatTiming.lap("format");
	//replace Date and Time anchors
	formatMsg.replace(QString("<a name=\"date\">"),QString("<a name=\"%1\">").arg(timeStamp));
	formatMsg.replace(QString("<a name=\"time\">"),QString("<a name=\"%1\">").arg(timeStamp));
	//replace Name anchors with GXS Id
	if (!gxsId.isNull()) {
		RsIdentityDetails details;
		QString strPreName = "";

		QString strGxsId = QString::fromStdString(gxsId.toStdString());
		rsIdentity->getIdDetails(gxsId, details);
		chatTiming.lap("name identity");
		bool isUnsigned = !(details.mFlags & RS_IDENTITY_FLAGS_PGP_LINKED);
		const bool unsignedIcon = isUnsigned && ui->textBrowser->getShowImages();
		if(unsignedIcon) {
			// Logged alone for the first three icons of the process, then from 20 ms:
			// tells a first-call cost (code paged in) from a cost at every message.
			static int unsignedIconCount = 0;
			++unsignedIconCount;
			ChatTiming iconTiming("unsigned author icon", message.size(), unsignedIconCount <= 3 ? 0 : 20);
			iconTiming.note("icon " + std::to_string(unsignedIconCount) + " since start");
            QIcon icon = FilesDefs::getIconFromQtResourcePath(":/icons/anonymous_blue_128.png");
			int height = ui->textBrowser->fontMetrics().height()*0.8;
			QImage image(icon.pixmap(height,height).toImage());
			QByteArray byteArray;
			QBuffer buffer(&byteArray);
			iconTiming.lap("pixmap");
            image.save(&buffer, "PNG"); // writes the image in PNG format inside the buffer
			iconTiming.lap("png");
			QString iconBase64 = QString::fromLatin1(byteArray.toBase64().data());
			strPreName = QString("<img src=\"data:image/png;base64,%1\" alt=\"[unsigned]\" />").arg(iconBase64);
		}
		chatTiming.lap(unsignedIcon ? "name icon (unsigned)" : "name icon");

		formatMsg.replace(QString("<a name=\"name\">")
		                  ,QString(strPreName).append("<a name=\"").append(PERSONID).append("%1 %2\">").arg(strGxsId, isUnsigned ? tr(" Unsigned"):""));
	} else {
		formatMsg.replace(QString("<a name=\"name\">"),"");
	}

	chatTiming.lap("name anchor");
	QTextCursor textCursor = QTextCursor(ui->textBrowser->textCursor());
	textCursor.movePosition(QTextCursor::End);
	textCursor.setBlockFormat(QTextBlockFormat ());
	ui->textBrowser->append(formatMsg);
	QTimer::singleShot(0, this, SLOT(checkVisibleAnchors()));	// shown without scrolling if the room has no scroll bar

	chatTiming.lap("append");
	if (ui->leSearch->isVisible()) {
		QString qsTextToFind=ui->leSearch->text();
		findText(qsTextToFind);
	}

	chatTiming.lap("search");
	resetStatusBar();

	chatTiming.lap("status bar");
	if (incoming && chatType == MSGTYPE_NORMAL) {
		emit newMessage(this);

		if (!isActive()) {
			newMessages = true;
		}

		emit infoChanged(this);

		if (msgRef.id != 0) {
			mUnreportedReads.push_back(msgRef);
			flushReadReceipts();
		}
	}
}

bool ChatWidget::isActive()
{
	if (!isVisible() || (window() && (!window()->isActiveWindow() || window()->isMinimized()))) {
		return false;
	}

	return true;
}

void ChatWidget::pasteText(const QString& S)
{
	//std::cerr << "In paste link" << std::endl;
	ui->chatTextEdit->insertHtml(S);
	setColorAndFont(false);
}

//void ChatWidget::pasteCreateMsgLink()
//{
//	RSettingsWin::showYourself(this, RSettingsWin::Chat);
//}

void ChatWidget::contextMenuTextBrowser(QPoint point)
{
	QMenu *contextMnu = ui->textBrowser->createStandardContextMenuFromPoint(point);

	contextMnu->addSeparator();
	contextMnu->addAction(ui->actionClearChatHistory);
	if (ui->textBrowser->textCursor().selection().toPlainText().length())
		contextMnu->addAction(ui->actionQuote);
	contextMnu->addAction(ui->actionDropPlacemark);

	if(ImageUtil::checkImage(ui->textBrowser, point))
	{
		if (! ui->textBrowser->getShowImages())
			contextMnu->addAction(ui->actionShow_Hidden_Images);

		ui->actionImport_sticker->setData(point);
		contextMnu->addAction(ui->actionImport_sticker);
	}

	QString anchor = ui->textBrowser->anchorForPosition(point);
	emit textBrowserAskContextMenu(contextMnu, anchor, point);

	contextMnu->exec(ui->textBrowser->viewport()->mapToGlobal(point));
	delete(contextMnu);
}

void ChatWidget::contextMenuSearchButton(QPoint /*point*/)
{
	QMenu *contextMnu = new QMenu;

	contextMnu->addSeparator();
	ui->actionFindCaseSensitively->setChecked(bFindCaseSensitively);
	contextMnu->addAction(ui->actionFindCaseSensitively);
	ui->actionFindWholeWords->setChecked(bFindWholeWords);
	contextMnu->addAction(ui->actionFindWholeWords);
	ui->actionMoveToCursor->setChecked(bMoveToCursor);
	contextMnu->addAction(ui->actionMoveToCursor);
	ui->actionSearchWithoutLimit->setChecked(bSearchWithoutLimit);
	contextMnu->addAction(ui->actionSearchWithoutLimit);

	contextMnu->exec(QCursor::pos());
	delete(contextMnu);
}

void ChatWidget::chatCharFormatChanged()
{
	if (inChatCharFormatChanged) {
		return;
	}

	inChatCharFormatChanged = true;

	// Reset font and color before inserting a character if edit box is empty
	// (color info disappears when the user deletes all text). The formatting chosen on the empty input (bold,
	// code...) is kept.
	if (ui->chatTextEdit->toPlainText().isEmpty()) {
		const QTextCharFormat current = ui->chatTextEdit->currentCharFormat();
		QTextCharFormat format;
		format.setForeground(currentColor);
		format.setFont(currentFont);
		format.merge(formattingOf(current));
		QTextCharFormat merged = current;
		merged.merge(format);
		if (merged != current)
			ui->chatTextEdit->mergeCurrentCharFormat(format);
		ui->chatTextEdit->setFocus();
	}

	inChatCharFormatChanged = false;
}

void ChatWidget::resetStatusBar()
{
	ui->typingLabel->clear();
	ui->typingPixmapLabel->clear();

	typing = false;

	emit infoChanged(this);
}

void ChatWidget::updateStatusTyping()
{
	if(Settings->getChatDoNotSendIsTyping())
		return;
	if (time(NULL) - lastStatusSendTime > 5)	// limit 'peer is typing' packets to at most every 10 sec
	{
#ifdef ONLY_FOR_LINGUIST
		tr("is typing...");
#endif
        rsChats->sendStatusString(chatId, "is typing...");
		lastStatusSendTime = time(NULL) ;
	}
}

void ChatWidget::updateLenOfChatTextEdit()
{
	if(sendingBlocked) return;

	QTextEdit *chatWidget = ui->chatTextEdit;
	QString text;
	chatInputHtml(chatWidget, text);
	std::wstring msg = text.toStdWString();

	uint32_t maxMessageSize = this->maxMessageSize();

	int charRemains = 0;
	if (maxMessageSize > 0) {
		charRemains = maxMessageSize - msg.length();
	}

	ui->sendButton->setEnabled(charRemains>=0);
	if (charRemains>0)
		text = tr("It remains %1 characters\nafter HTML conversion.").arg(charRemains);
	else if(charRemains<0)
		text = tr("Warning: This message is too big of %1 characters\nafter HTML conversion.").arg((0-charRemains));
	else
		text = "";

	ui->sendButton->setToolTip(text);
	ui->chatTextEdit->setToolTip(text);
}

void ChatWidget::sendChat()
{
	if (!ui->sendButton->isEnabled()){
		//Something block sending
		return;
	}

	QTextEdit *chatWidget = ui->chatTextEdit;

	if (chatWidget->toPlainText().isEmpty()) {
		// nothing to send
		return;
	}

	QString text;
	if (ui->actionSendAsPlainText->isChecked()){
		text = chatWidget->toPlainText();
		text.replace(QChar(QChar::ObjectReplacementCharacter),"");//Char used when image on text.
		// Sent as HTML, so that a "<" or a "&" of the text is shown as typed and not read as markup.
		if (!text.isEmpty())
			text = "<span>" + text.toHtmlEscaped().replace("\n", "<br/>") + "</span>";
	} else {
		chatInputHtml(chatWidget, text,
		              (ui->actionNoEmbed->isChecked() ? RSHTML_FORMATTEXT_NO_EMBED : 0)
		              + (ui->actionSend_as_CommonMark->isChecked() ? RSHTML_FORMATTEXT_USE_CMARK : 0) );
	}
	std::string msg = text.toUtf8().constData();

	if (msg.empty()) {
		// nothing to send
		return;
	}

#ifdef CHAT_DEBUG
	std::cout << "ChatWidget:sendChat " << std::endl;
#endif
	emit aboutToSendMessage(this);
    rsChats->sendChat(chatId, msg);

	chatWidget->clear();
	// workaround for Qt bug - http://bugreports.qt.nokia.com/browse/QTBUG-2533
	// QTextEdit::clear() does not reset the CharFormat if document contains hyperlinks that have been accessed.
	chatWidget->setCurrentCharFormat(QTextCharFormat ());
}

void ChatWidget::on_closeInfoFrameButton_clicked()
{
	ui->info_Frame->setVisible(false);
}

void ChatWidget::on_searchButton_clicked(bool bValue)
{
	if (firstSearch)
		qpSave_leSearch=ui->leSearch->palette();

	removeFoundText();

	ui->searchBefore->setVisible(false);//findText set it to true
	ui->searchAfter->setVisible(false);//findText set it to true
	ui->leSearch->setPalette(qpSave_leSearch);
	if (bValue) {
		ui->leSearch->setFocus();
		if (!ui->leSearch->isVisible()){//Take text selected if leSearch is Invisible
			if (ui->textBrowser->textCursor().selectedText().length()>0) {
				ui->leSearch->setText(ui->textBrowser->textCursor().selectedText());
				findText(ui->leSearch->text());
			} else if(ui->chatTextEdit->textCursor().selectedText().length()>0) {
				ui->leSearch->setText(ui->chatTextEdit->textCursor().selectedText());
				findText(ui->leSearch->text());
			}
		}
		if (!ui->leSearch->text().isEmpty())
			findText(ui->leSearch->text());

	} else {
		//Erase last result Cursor
		QTextDocument *qtdDocument = ui->textBrowser->document();
		qtcCurrent=QTextCursor(qtdDocument);
	}
	ui->leSearch->setVisible(bValue);
  	ui->markButton->setVisible(bValue);

	if (!bValue) {
		// The hidden search field had the focus, which Qt would pass to the history: the text being typed gets it.
		QTextCursor cursor = ui->textBrowser->textCursor();
		cursor.clearSelection();
		ui->textBrowser->setTextCursor(cursor);
		ui->chatTextEdit->setFocus();
	}
}
void ChatWidget::on_searchBefore_clicked()
{
	findText(ui->leSearch->text(),true,true);
}
void ChatWidget::on_searchAfter_clicked()
{
	findText(ui->leSearch->text(),false,true);
}

void ChatWidget::toogle_FindCaseSensitively()
{
	bFindCaseSensitively=!bFindCaseSensitively;
}

void ChatWidget::toogle_FindWholeWords()
{
	bFindWholeWords=!bFindWholeWords;
}

void ChatWidget::toogle_MoveToCursor()
{
	bMoveToCursor=!bMoveToCursor;
}

void ChatWidget::toogle_SeachWithoutLimit()
{
	bSearchWithoutLimit=!bSearchWithoutLimit;
}

bool ChatWidget::findText(const QString& qsStringToFind)
{
	return findText(qsStringToFind, false,false);
}

bool ChatWidget::findText(const QString& qsStringToFind, bool bBackWard, bool bForceMove)
{
	QTextDocument *qtdDocument = ui->textBrowser->document();
	bool bFound = false;

	removeFoundText();

	if (qsLastsearchText!=qsStringToFind)
		qtcCurrent=QTextCursor(qtdDocument);
	qsLastsearchText=qsStringToFind;

	if (!qsStringToFind.isEmpty())
	{
		bool bFirstFound = true;
		uint uiFoundCount = 0;

		QPalette qpBackGround=ui->leSearch->palette();

		QTextCursor qtcHighLight(qtdDocument);
		QTextCursor qtcCursor(qtdDocument);

		QTextCharFormat qtcfPlainFormat(qtcHighLight.charFormat());
		QTextCharFormat qtcfColorFormat = qtcfPlainFormat;
		qtcfColorFormat.setBackground(QBrush(cFoundColor));

		if (ui->textBrowser->textCursor().selectedText().length()>0)
			qtcCurrent=ui->textBrowser->textCursor();
		if (bBackWard) qtcHighLight.setPosition(qtdDocument->characterCount()-1);

		qtcCursor.beginEditBlock();

		while(!qtcHighLight.isNull()
					&& ( (!bBackWard && !qtcHighLight.atEnd())
							 || (bBackWard && !qtcHighLight.atStart())
							 ))
		{

			QTextDocument::FindFlags qtdFindFlag;
			if (bFindCaseSensitively) qtdFindFlag|=QTextDocument::FindCaseSensitively;
			if (bFindWholeWords) qtdFindFlag|=QTextDocument::FindWholeWords;
			if (bBackWard) qtdFindFlag|=QTextDocument::FindBackward;

			qtcHighLight=qtdDocument->find(qsStringToFind,qtcHighLight, qtdFindFlag);
			if(!qtcHighLight.isNull())
			{
				bFound=true;

				if (!bFirstFound)
				{
					if (smFoundCursor.size()<uiMaxSearchLimitColor || bSearchWithoutLimit)// stop after uiMaxSearchLimitColor
					{
						QTextCharFormat qtcfSave= qtcHighLight.charFormat();
						smFoundCursor[qtcHighLight]=qtcfSave;
						qtcHighLight.mergeCharFormat(qtcfColorFormat);
					}
				}

				if (bFirstFound &&
						((bBackWard && (qtcHighLight.position()<qtcCurrent.position()))
						 || (!bBackWard && (qtcHighLight.position()>qtcCurrent.position()))
						 ))
				{
					bFirstFound=false;
					qtcCurrent=qtcHighLight;
					if (bMoveToCursor || bForceMove) ui->textBrowser->setTextCursor(qtcHighLight);

				}


				if (uiFoundCount<UINT_MAX)
					uiFoundCount+=1;
			}
		}

		if (bFound)
		{
			qpBackGround.setColor(QPalette::Base,QColor(0,200,0));
			ui->leSearch->setToolTip(QString::number(uiFoundCount)+tr(" items found."));
		} else {
			qpBackGround.setColor(QPalette::Base,QColor(200,0,0));
			ui->leSearch->setToolTip(tr("No items found."));
		}
		ui->leSearch->setPalette(qpBackGround);

		qtcCursor.endEditBlock();

		ui->searchBefore->setVisible((!bFirstFound || (!bBackWard && bFound)));
		ui->searchAfter->setVisible((!bFirstFound || (bBackWard && bFound)));

		firstSearch = false;
	} else { //if (!qsStringToFind.isEmpty())
		ui->leSearch->setPalette(qpSave_leSearch);
	}

	return bFound;

}

void ChatWidget::removeFoundText()
{
	for(std::map<QTextCursor,QTextCharFormat>::const_iterator it=smFoundCursor.begin();it!=smFoundCursor.end();++it)
	{
		QTextCursor qtcCurrent=it->first;
		QTextCharFormat qtcfCurrent=it->second;
		qtcCurrent.setCharFormat(qtcfCurrent);
	}
	smFoundCursor.clear();
}

void ChatWidget::on_markButton_clicked(bool bValue)
{
	if (bValue)
	{
		if (ui->textBrowser->textCursor().selectedText().length()>0)
		{
			qtcMark=ui->textBrowser->textCursor();
			ui->markButton->setToolTip(tr("<b>Return to marked text</b><br><i>Ctrl+M</i>"));

		} else { bValue=false;}
	} else {
		if (qtcMark.position()!=0)
		{
			ui->textBrowser->setTextCursor(qtcMark);
			qtcMark=QTextCursor(ui->textBrowser->document());
			ui->markButton->setToolTip(tr("<b>Mark this selected text</b><br><i>Ctrl+M</i>"));

		}
	}
	ui->markButton->setChecked(bValue);
}

void ChatWidget::chooseColor()
{
	QColor color = QColorDialog::getColor(currentColor, window(), "", QColorDialog::ShowAlphaChannel);
	if (color.isValid()) {
		currentColor = color;
		PeerSettings->setPrivateChatColor(chatId, currentColor.name());
		colorChanged();
		setColorAndFont(false);
	}
}

void ChatWidget::colorChanged()
{
	QPixmap pix(16, 16);
	pix.fill(currentColor);
	ui->actionChooseColor->setIcon(pix);
}

void ChatWidget::chooseFont()
{
	bool ok;
	//Use NULL as parent as with this QFontDialog don't take care of title nether options.
	QFont font = misc::getFont(&ok, currentFont, nullptr, tr("Choose your font."));

	if (ok) {
		QTextCursor cursor = ui->chatTextEdit->textCursor();

		if (cursor.selection().isEmpty()){
			currentFont = font;
			setFont();
		} else {
			// Merge Format doesn't works for only selection.
			// and charFormat() get format for last char.
			QTextCursor selCurs = cursor;
			QTextCursor lastCurs = cursor;
			int pos = cursor.selectionStart();
			lastCurs.setPosition(pos);
			do
			{
				// Get format block in selection iterating char one by one
				selCurs.setPosition(++pos);
				if (selCurs.charFormat() != lastCurs.charFormat())
				{
					// New char format, format last block. Code keeps the code font.
					QTextCharFormat charFormat = lastCurs.charFormat();
					const bool code = isCodeFormat(charFormat);
					charFormat.setFont(font);
					if (code)
						charFormat.merge(codeCharFormat());
					lastCurs.setCharFormat(charFormat);
					// Last block formated, start it to current char.
					lastCurs.setPosition(pos-1);
				}
				// Add current char.
				lastCurs.setPosition(pos, QTextCursor::KeepAnchor);
			} while (pos < cursor.selectionEnd());

			// Now format last block
			if (lastCurs.selectionStart() != lastCurs.selectionEnd())
			{
				QTextCharFormat charFormat = lastCurs.charFormat();
				const bool code = isCodeFormat(charFormat);
				charFormat.setFont(font);
				if (code)
					charFormat.merge(codeCharFormat());
				lastCurs.setCharFormat(charFormat);
			}
		}
	}
}

void ChatWidget::resetFont()
{
	currentFont.fromString(Settings->getChatScreenFont());
	setFont();
}

void ChatWidget::resetFonts()
{
	currentFont.fromString(Settings->getChatScreenFont());
	setColorAndFont(true);
	PeerSettings->setPrivateChatFont(chatId, currentFont.toString());
}

void ChatWidget::setColorAndFont(bool both)
{
	QTextCharFormat format;
	format.setForeground(currentColor);
	format.setFont(currentFont);
	mergeKeepingCode(ui->chatTextEdit, format);

	if (both)
	{
		QStringList fontdata=currentFont.toString().split(",");
		QString stylesheet="font-family: '"+fontdata[0]+"'; font-size: "+fontdata[1]+"pt;";
		if (currentFont.bold()) stylesheet+=" font-weight: bold;";
		if (currentFont.italic()) stylesheet+=" font-style: italic;";
		if (currentFont.underline()) stylesheet+=" text-decoration: underline;";
		ui->textBrowser->setStyleSheet(stylesheet);
	}

	ui->chatTextEdit->setFocus();
}

void ChatWidget::setFont()
{
	setColorAndFont(false);
	PeerSettings->setPrivateChatFont(chatId, currentFont.toString());
}

/* The formatting toolbar, above the input: bold, italic, underline, strikethrough, code, code block, bullet list and
 * "Markdown to formatting". The button beside the font button shows or hides it (setting "Chat/ShowFormatBar").
 * The shortcuts (Ctrl+B, Ctrl+I, Ctrl+U) work in the input, the toolbar shown or not. */
void ChatWidget::setupFormatBar(const QSize &iconSize)
{
	ui->actionBold->setShortcut(QKeySequence::Bold);
	ui->actionItalic->setShortcut(QKeySequence::Italic);
	ui->actionUnderline->setShortcut(QKeySequence::Underline);

	connect(ui->actionBold, &QAction::triggered, this, &ChatWidget::textBold);
	connect(ui->actionItalic, &QAction::triggered, this, &ChatWidget::textItalic);
	connect(ui->actionUnderline, &QAction::triggered, this, &ChatWidget::textUnderline);
	connect(ui->actionStrike, &QAction::triggered, this, &ChatWidget::textStrike);
	connect(ui->actionCode, &QAction::triggered, this, &ChatWidget::textCode);
	connect(ui->actionCodeBlock, &QAction::triggered, this, &ChatWidget::textCodeBlock);
	connect(ui->actionBulletList, &QAction::triggered, this, &ChatWidget::textBulletList);

	QList<QList<QAction*> > groups;
	groups << (QList<QAction*>() << ui->actionBold << ui->actionItalic << ui->actionUnderline << ui->actionStrike);
	groups << (QList<QAction*>() << ui->actionCode << ui->actionCodeBlock << ui->actionBulletList);
#ifdef RS_CHAT_MARKDOWN
	connect(ui->actionMarkdownToFormatting, &QAction::triggered, this, &ChatWidget::markdownToFormatting);
	groups << (QList<QAction*>() << ui->actionMarkdownToFormatting);
	ui->chatTextEdit->addContextMenuAction(ui->actionMarkdownToFormatting);
#endif

	// The buttons are a little smaller than those of the toolbar below the input, with the same spacing; a line
	// separates the groups.
	const int buttonIcon = qRound(iconSize.height() * 0.85);
	mFormatBar = new QFrame(this);
	mFormatBar->setObjectName("formatBar");
	QHBoxLayout *layout = new QHBoxLayout(mFormatBar);
	layout->setContentsMargins(0, 3, 0, 3);
	layout->setSpacing(3);
	foreach (const QList<QAction*> &group, groups) {
		if (layout->count() > 0) {
			QFrame *separator = new QFrame(mFormatBar);
			separator->setFrameShape(QFrame::VLine);
			separator->setFrameShadow(QFrame::Sunken);
			separator->setFixedHeight(buttonIcon);
			layout->addSpacing(2);
			layout->addWidget(separator);
			layout->addSpacing(2);
		}
		foreach (QAction *action, group) {
			// The glyph of the .ui icon, drawn again in the colour of the chat icons.
			const QImage glyph = action->icon().pixmap(256, 256).toImage();
			action->setIcon(formatIcon(action == ui->actionCodeBlock ? codeBlockGlyph(glyph) : glyph));
			if (!action->shortcut().isEmpty())
				action->setToolTip(QString("%1 (%2)").arg(action->toolTip(), action->shortcut().toString(QKeySequence::NativeText)));
			action->setShortcutContext(Qt::WidgetShortcut);
			ui->chatTextEdit->addAction(action);

			QToolButton *button = new QToolButton(mFormatBar);
			button->setObjectName(action->objectName().replace("action", "format") + "Button");
			button->setDefaultAction(action);
			button->setAutoRaise(true);
			button->setFocusPolicy(Qt::NoFocus);
			button->setIconSize(action->icon().actualSize(QSize(4 * buttonIcon, buttonIcon)));
			layout->addWidget(button);
		}
	}
	layout->addStretch();
	// One row of buttons: the bar keeps its height when the splitter gives the input more or less room.
	mFormatBar->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Fixed);
	ui->chatTextVLayout->insertWidget(ui->chatTextVLayout->indexOf(ui->chatTextEditHSplitter), mFormatBar);

	ui->actionShowFormatBar->setIcon(formatBarToggleIcon());
	mFormatButton = new QToolButton(ui->toolBar);
	mFormatButton->setObjectName("formatButton");
	mFormatButton->setDefaultAction(ui->actionShowFormatBar);
	mFormatButton->setAutoRaise(true);
	mFormatButton->setFocusPolicy(Qt::NoFocus);
	mFormatButton->setIconSize(iconSize);
	ui->toolBarFrameHLayout->insertWidget(ui->toolBarFrameHLayout->indexOf(ui->fontcolorButton) + 1, mFormatButton);
	const bool show = Settings->valueFromGroup("Chat", "ShowFormatBar", true).toBool();
	ui->actionShowFormatBar->setChecked(show);
	mFormatBar->setVisible(show);
	connect(ui->actionShowFormatBar, &QAction::toggled, this, &ChatWidget::showFormatBar);

	connect(ui->chatTextEdit->document(), &QTextDocument::contentsChange, this, &ChatWidget::inputContentsChange);
	connect(ui->chatTextEdit, &QTextEdit::currentCharFormatChanged, this, &ChatWidget::updateFormatActions);
	connect(ui->chatTextEdit, &QTextEdit::cursorPositionChanged, this, &ChatWidget::updateFormatActions);
	connect(ui->chatTextEdit, &QTextEdit::selectionChanged, this, &ChatWidget::updateFormatActions);
	connect(ui->actionSendAsPlainText, &QAction::toggled, this, &ChatWidget::updateFormatActions);
	updateFormatActions();
}

void ChatWidget::showFormatBar(bool show)
{
	mFormatBar->setVisible(show);
	Settings->setValueToGroup("Chat", "ShowFormatBar", show);
}

// The buttons follow the text at the cursor; a message sent as plain text has no formatting.
void ChatWidget::updateFormatActions()
{
	const QTextCursor cursor = ui->chatTextEdit->textCursor();
	const QTextCharFormat format = ui->chatTextEdit->currentCharFormat();
	ui->actionBold->setChecked(format.fontWeight() > QFont::Normal);
	ui->actionItalic->setChecked(format.fontItalic());
	ui->actionUnderline->setChecked(format.fontUnderline());
	ui->actionStrike->setChecked(format.fontStrikeOut());
	ui->actionCode->setChecked(isCodeFormat(format));
	ui->actionCodeBlock->setChecked(cursor.blockFormat().nonBreakableLines());
	ui->actionBulletList->setChecked(cursor.currentList() != nullptr);

	const bool rich = !ui->actionSendAsPlainText->isChecked();
	foreach (QAction *action, QList<QAction*>() << ui->actionBold << ui->actionItalic << ui->actionUnderline
	         << ui->actionStrike << ui->actionCode << ui->actionCodeBlock << ui->actionBulletList)
		action->setEnabled(rich);
	ui->actionMarkdownToFormatting->setEnabled(rich && cursor.hasSelection());
}

/* Text inserted in the input other than by typing (a paste) is made as if typed: with "Code" pressed it becomes code
 * (rich text pasted keeps its own format otherwise), and smiley images (text copied from a chat view, where the
 * smileys are shown as images) become their text codes again, so that a friend sees them as smileys in text and as
 * typed in code, which an image could not be. Done once the change is over, in the same step of undo. */
void ChatWidget::inputContentsChange(int position, int removed, int added)
{
	QTextDocument *document = ui->chatTextEdit->document();
	// Text added, not a change of format (the same length): "Code" turned off on a selection or a code block stays so
	const bool code = added > removed && ui->actionCode->isChecked() && !ui->actionSendAsPlainText->isChecked();
	bool image = false;
	bool notCode = false;
	for (int i = position; i < position + added && !image; ++i)
		image = document->characterAt(i) == QChar::ObjectReplacementCharacter;
	if (code && !image) {
		QTextCursor inserted(document);
		for (int i = position; i < position + added && !notCode; ++i) {
			if (document->characterAt(i).isSpace())	// the paragraph separators too: the last character is one
				continue;
			inserted.setPosition(i + 1);
			notCode = !isCodeFormat(inserted.charFormat());
		}
	}
	if (!image && !notCode)
		return;

	const bool queued = mInsertedFrom >= 0;
	mInsertedFrom = queued ? qMin(mInsertedFrom, position) : position;
	mInsertedTo = queued ? qMax(mInsertedTo, position + added) : position + added;
	mInsertedCode = (queued && mInsertedCode) || code;
	if (!queued)
		QTimer::singleShot(0, this, &ChatWidget::insertedTextAsTyped);
}

void ChatWidget::insertedTextAsTyped()
{
	QTextDocument *document = ui->chatTextEdit->document();
	const int from = mInsertedFrom;
	const int to = qMin(mInsertedTo, document->characterCount() - 1);
	const bool code = mInsertedCode;
	mInsertedFrom = mInsertedTo = -1;
	mInsertedCode = false;
	if (from < 0 || from >= to)
		return;

	QTextCursor cursor(document);
	cursor.joinPreviousEditBlock();
	if (code) {
		cursor.setPosition(from);
		cursor.setPosition(to, QTextCursor::KeepAnchor);
		cursor.mergeCharFormat(codeCharFormat());
	}

	struct Smiley { int position; QString code; QTextCharFormat format; };
	QList<Smiley> smileys;
	for (QTextBlock block = document->findBlock(from); block.isValid() && block.position() < to; block = block.next()) {
		for (QTextBlock::iterator it = block.begin(); !it.atEnd(); ++it) {
			const QTextFragment fragment = it.fragment();
			if (fragment.position() + fragment.length() <= from || fragment.position() >= to || !fragment.charFormat().isImageFormat())
				continue;
			const QString smiley = RsHtml::smileyCode(fragment.charFormat().toImageFormat().name());
			if (smiley.isEmpty())
				continue;
			QTextCharFormat format = fragment.charFormat();
			format.setObjectType(QTextFormat::NoObject);
			format.clearProperty(QTextFormat::ImageName);
			format.clearProperty(QTextFormat::ImageWidth);
			format.clearProperty(QTextFormat::ImageHeight);
			for (int i = 0; i < fragment.length(); ++i)
				smileys << Smiley{fragment.position() + i, smiley, format};
		}
	}

	// From the end, so that the positions before stay right. A smiley needs a space (or the line's end) on each side.
	for (int i = smileys.size() - 1; i >= 0; --i) {
		const Smiley &smiley = smileys.at(i);
		const QChar before = smiley.position > 0 ? document->characterAt(smiley.position - 1) : QChar(' ');
		const QChar after = document->characterAt(smiley.position + 1);
		QString text = smiley.code;
		if (!before.isSpace())
			text.prepend(' ');
		if (!after.isSpace() && !after.isNull())
			text.append(' ');
		cursor.setPosition(smiley.position);
		cursor.setPosition(smiley.position + 1, QTextCursor::KeepAnchor);
		cursor.insertText(text, smiley.format);
	}
	cursor.endEditBlock();
}

/* Formats the selection; without one, the word the cursor is in. At the start or the end of a word, as right after a
 * word just typed, the format is only for the text typed next. */
void ChatWidget::mergeFormatOnWordOrSelection(const QTextCharFormat &format)
{
	QTextCursor cursor = ui->chatTextEdit->textCursor();
	if (!cursor.hasSelection()) {
		const int position = cursor.position();
		cursor.select(QTextCursor::WordUnderCursor);
		if (cursor.selectionStart() == position || cursor.selectionEnd() == position)
			cursor.clearSelection();
	}
	cursor.mergeCharFormat(format);
	ui->chatTextEdit->mergeCurrentCharFormat(format);
	ui->chatTextEdit->setFocus();
}

void ChatWidget::textBold()
{
	QTextCharFormat format;
	format.setFontWeight(ui->actionBold->isChecked() ? QFont::Bold : QFont::Normal);
	mergeFormatOnWordOrSelection(format);
}

void ChatWidget::textItalic()
{
	QTextCharFormat format;
	format.setFontItalic(ui->actionItalic->isChecked());
	mergeFormatOnWordOrSelection(format);
}

void ChatWidget::textUnderline()
{
	QTextCharFormat format;
	format.setFontUnderline(ui->actionUnderline->isChecked());
	mergeFormatOnWordOrSelection(format);
}

void ChatWidget::textStrike()
{
	QTextCharFormat format;
	format.setFontStrikeOut(ui->actionStrike->isChecked());
	mergeFormatOnWordOrSelection(format);
}

void ChatWidget::textCode()
{
	mergeFormatOnWordOrSelection(ui->actionCode->isChecked() ? codeCharFormat() : textCharFormat(currentFont));
}

// Code block: the lines of the selection (or the line of the cursor), whole.
void ChatWidget::textCodeBlock()
{
	const bool on = ui->actionCodeBlock->isChecked();
	const QTextCharFormat format = on ? codeCharFormat() : textCharFormat(currentFont);
	QTextCursor cursor = ui->chatTextEdit->textCursor();
	cursor.beginEditBlock();
	setCodeBlock(cursor, on, format);
	cursor.endEditBlock();
	ui->chatTextEdit->mergeCurrentCharFormat(format);
	ui->chatTextEdit->setFocus();
	updateFormatActions();
}

void ChatWidget::textBulletList()
{
	QTextCursor cursor = ui->chatTextEdit->textCursor();
	cursor.beginEditBlock();
	if (ui->actionBulletList->isChecked()) {
		QTextListFormat listFormat;
		listFormat.setStyle(QTextListFormat::ListDisc);
		cursor.createList(listFormat);
	} else {
		QTextDocument *document = cursor.document();
		const QTextBlock last = document->findBlock(cursor.selectionEnd());
		for (QTextBlock block = document->findBlock(cursor.selectionStart()); block.isValid(); block = block.next()) {
			if (QTextList *list = block.textList()) {
				list->remove(block);
				QTextBlockFormat blockFormat = block.blockFormat();
				blockFormat.setIndent(0);
				QTextCursor(block).setBlockFormat(blockFormat);
			}
			if (block == last)
				break;
		}
	}
	cursor.endEditBlock();
	ui->chatTextEdit->setFocus();
	updateFormatActions();
}

/* Markdown to formatting: the selected text, read as Markdown, replaced by the formatting it describes, in one step
 * of undo. The text keeps the chat font and colour; code (inline and blocks) gets the format of the toolbar's Code
 * and Code block, and the lines keep no margin, as typed lines. */
void ChatWidget::markdownToFormatting()
{
#ifdef RS_CHAT_MARKDOWN
	QTextCursor cursor = ui->chatTextEdit->textCursor();
	if (!cursor.hasSelection())
		return;

	QTextDocument markdown;
	markdown.setMarkdown(cursor.selection().toPlainText());

	QTextCharFormat text;
	text.setForeground(currentColor);
	text.setFont(currentFont);
	const QTextCharFormat code = codeCharFormat();

	struct Run { int position; int length; QTextCharFormat format; };
	QList<Run> runs;
	QList<QTextBlock> codeBlocks;
	QList<QTextBlock> emptyCodeEnds;	// the empty line Qt 5 leaves at the end of a code block
	for (QTextBlock block = markdown.begin(); block.isValid(); block = block.next()) {
		const QTextBlockFormat blockFormat = block.blockFormat();
		const bool codeBlock = blockFormat.nonBreakableLines() || blockFormat.hasProperty(QTextFormat::BlockCodeFence)
		                       || blockFormat.hasProperty(QTextFormat::BlockCodeLanguage);
		if (codeBlock) {
			const QTextBlockFormat next = block.next().blockFormat();
			const bool nextIsCode = block.next().isValid() && (next.nonBreakableLines() || next.hasProperty(QTextFormat::BlockCodeFence)
			                                                   || next.hasProperty(QTextFormat::BlockCodeLanguage));
			if (block.length() <= 1 && !nextIsCode && block != markdown.begin())
				emptyCodeEnds << block;
			else
				codeBlocks << block;
		}
		for (QTextBlock::iterator it = block.begin(); !it.atEnd(); ++it) {
			const QTextFragment fragment = it.fragment();
			QTextCharFormat format = text;
			format.merge(fragment.charFormat());
			if (codeBlock || isCodeFormat(fragment.charFormat()))
				format.merge(code);
			runs << Run{fragment.position(), fragment.length(), format};
		}
	}

	QTextCursor edit(&markdown);
	foreach (const Run &run, runs) {
		edit.setPosition(run.position);
		edit.setPosition(run.position + run.length, QTextCursor::KeepAnchor);
		edit.setCharFormat(run.format);
	}
	for (QTextBlock block = markdown.begin(); block.isValid(); block = block.next()) {
		QTextBlockFormat blockFormat = block.blockFormat();
		blockFormat.setTopMargin(0);
		blockFormat.setBottomMargin(0);
		QTextCursor(block).setBlockFormat(blockFormat);
	}
	foreach (const QTextBlock &block, codeBlocks)
		setCodeBlock(QTextCursor(block), true, code);
	for (int i = emptyCodeEnds.size() - 1; i >= 0; --i) {
		QTextCursor end(emptyCodeEnds.at(i));
		end.movePosition(QTextCursor::PreviousCharacter, QTextCursor::KeepAnchor);
		end.removeSelectedText();
	}

	cursor.beginEditBlock();
	cursor.insertFragment(QTextDocumentFragment(&markdown));
	cursor.endEditBlock();
	ui->chatTextEdit->setTextCursor(cursor);
	ui->chatTextEdit->setFocus();
#endif
}

void ChatWidget::smileyWidget()
{
	Emoticons::showSmileyWidget(this, ui->emoteiconButton, SLOT(addSmiley()), true);
}

void ChatWidget::addSmiley()
{
	QString smiley = qobject_cast<QPushButton*>(sender())->toolTip().split("|").first();
	// add trailing space
	smiley += QString(" ");
	// add preceding space when needed (not at start of text or preceding space already exists)
	QString plainText = ui->chatTextEdit->toPlainText();

        int startPosition = ui->chatTextEdit->textCursor().position();
        if (startPosition > 0)
            startPosition -= 1;

        QChar start = plainText[startPosition];
	if(!ui->chatTextEdit->textCursor().atStart() && start != QChar(' '))
		smiley = QString(" ") + smiley;

	ui->chatTextEdit->textCursor().insertText(smiley);
}

void ChatWidget::stickerWidget()
{
	Emoticons::showStickerWidget(this, ui->stickerButton, SLOT(sendSticker()), true);
}

void ChatWidget::sendSticker()
{
	if(sendingBlocked) return;
	QString sticker = qobject_cast<QPushButton*>(sender())->statusTip();
	QString encodedImage;
	if (RsHtml::makeEmbeddedImage(sticker, encodedImage, 640*480, maxMessageSize() - 200, "sticker")) {		//-200 for the html stuff
		RsHtml::optimizeHtml(encodedImage, 0);
		std::string msg = encodedImage.toUtf8().constData();
		emit aboutToSendMessage(this);
        rsChats->sendChat(chatId, msg);
	}
}

void ChatWidget::clearChatHistory()
{
	ui->textBrowser->clear();
	mHeldChatMsgs.clear();
	on_searchButton_clicked(false);
	ui->markButton->setChecked(false);
	if (chatType() == CHATTYPE_LOBBY) {
		if (notify) notify->chatLobbyCleared(chatId.toLobbyId(),"");
	}
    rsChats->clearChatLobby(chatId);
}

void ChatWidget::deleteChatHistory()
{
	if ((QMessageBox::question(this, "RetroShare", tr("Do you really want to physically delete the history?"), QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes)) == QMessageBox::Yes) {
		clearChatHistory();
        rsHistory->clear(chatId);
	}
}

void ChatWidget::messageHistory()
{
	if (!imBrowser)
		imBrowser = new ImHistoryBrowser(chatId, ui->chatTextEdit, this->title, window());
	imBrowser->show();
}

// The file pickers below belong to this widget: their callbacks never run once it is gone
void ChatWidget::addExtraFile()
{
	misc::openFileNames(this, RshareSettings::LASTDIR_EXTRAFILE, tr("Add Extra File"), "", [this](const QStringList& files)
	{
		ui->hashBox->addAttachments(files,mDefaultExtraFileFlags /*, 0*/);
	});
}

void ChatWidget::addExtraPicture()
{
	misc::openFileName(this, RshareSettings::LASTDIR_IMAGES, tr("Load Picture File"), "Pictures (*.png *.xpm *.jpg *.jpeg *.gif *.webp )", [this](const QString& file)
	{
		QString encodedImage;
		uint32_t maxMessageSize = this->maxMessageSize();
        if (RsHtml::makeEmbeddedImage(file, encodedImage, 640*480, maxMessageSize - 200)) {		//-200 for the html stuff
			QTextDocumentFragment fragment = QTextDocumentFragment::fromHtml(encodedImage);
			ui->chatTextEdit->textCursor().insertFragment(fragment);
		}
	});
}

void ChatWidget::fileHashingFinished(QList<HashedFile> hashedFiles)
{
	std::cerr << "ChatWidget::fileHashingFinished() started." << std::endl;

	QString message;

	QList<HashedFile>::iterator it;
	for (it = hashedFiles.begin(); it != hashedFiles.end(); ++it) {
		HashedFile& hashedFile = *it;
		QString ext = QFileInfo(hashedFile.filename).suffix().toUpper();

		RetroShareLink link;

		// We dont use extra links anymore, since files in the extra list can always be accessed using anonymous+encrypted FT.

		link = RetroShareLink::createFile(hashedFile.filename, hashedFile.size, QString::fromStdString(hashedFile.hash.toStdString()));

		if (hashedFile.flag & HashedFile::Picture) {
			message += QString("<img src=\"file:///%1\" width=\"100\" height=\"100\">").arg(hashedFile.filepath);
			message+="<br>";
		} else {
			bool preview = false;
			if(hashedFiles.size()==1 && (ext == "JPG" || ext == "PNG" || ext == "JPEG" || ext == "GIF"))
			{
				QString encodedImage;
				uint32_t maxMessageSize = this->maxMessageSize();
				if (RsHtml::makeEmbeddedImage(hashedFile.filepath, encodedImage, 640*480, maxMessageSize - 200 - link.toHtmlSize().length()))
				{	QTextDocumentFragment fragment = QTextDocumentFragment::fromHtml(encodedImage);
					ui->chatTextEdit->textCursor().insertFragment(fragment);
					preview=true;
				}
			}
			if(!preview)
			{
				QString image = FilesDefs::getImageFromFilename(hashedFile.filename, false);
				if (!image.isEmpty()) {
					message += QString("<img src=\"%1\">").arg(image);
				}
			}
		}
		message += link.toHtmlSize();

		if (it != hashedFiles.end()) {
			message += "<BR>";
		}
	}

#ifdef CHAT_DEBUG
	std::cerr << "ChatWidget::fileHashingFinished message : " << message.toStdString() << std::endl;
#endif

    ui->chatTextEdit->insertHtml(message);

}

bool ChatWidget::fileSave()
{
	if (fileName.isEmpty())
		return fileSaveAs();

	QFile file(fileName);
	if (!file.open(QFile::WriteOnly))
		return false;
	QTextStream ts(&file);
#if QT_VERSION >= QT_VERSION_CHECK (6, 0, 0)
	ts.setEncoding(QStringConverter::Utf8);
#else
	ts.setCodec(QTextCodec::codecForName("UTF-8"));
#endif
	QString text = ui->textBrowser->document()->toPlainText();
	text.remove(QChar(QChar::ObjectReplacementCharacter));//Char used when image on text.
	ts << text;
	ui->textBrowser->document()->setModified(false);
	return true;
}

bool ChatWidget::fileSaveAs()
{
	QString fn;
	if (misc::getSaveFileName(window(), RshareSettings::LASTDIR_HISTORY, tr("Save as..."), tr("Text File (*.txt );;All Files (*)"), fn)) {
		setCurrentFileName(fn);
		return fileSave();
	}

	return false;
}

void ChatWidget::setCurrentFileName(const QString &fileName)
{
	this->fileName = fileName;
	ui->textBrowser->document()->setModified(false);

	setWindowModified(false);
}

void ChatWidget::updateStatus(const ChatId& cid, RsStatusValue status)
{
    if (! (chatType() == CHATTYPE_PRIVATE || chatType() == CHATTYPE_DISTANT))
    {
        // updateTitle is used
        return;
    }

    //    // make virtual peer id from gxs id in case of distant chat
    //    RsPeerId vpid;
    //    if(chatId.isDistantChatId())
    //        vpid = RsPeerId(chatId.toDistantChatId());
    //    else
    //        vpid = chatId.toPeerId();

    /* set font size for status  */
    if (!(cid == chatId))
        return;

    // the peers status has changed

    QString tooltip_info ;
    QString peerName ;

    if(chatId.isDistantChatId())
    {
        DistantChatPeerInfo dcpinfo ;
        RsIdentityDetails details  ;

        if(rsChats->getDistantChatStatus(chatId.toDistantChatId(),dcpinfo))
        {
            if(rsIdentity->getIdDetails(dcpinfo.to_id,details))
                peerName = QString::fromUtf8( details.mNickname.c_str() ) ;
            else
                peerName = QString::fromStdString(dcpinfo.to_id.toStdString()) ;

            tooltip_info = QString("Identity Id: ")+QString::fromStdString(dcpinfo.to_id.toStdString());
        }
        else
        {
            peerName = QString::fromStdString(chatId.toDistantChatId().toStdString()) ;
            tooltip_info = QString("Identity Id: unknown (bug?)");
        }
    }
    else
    {
        peerName = QString::fromUtf8(rsPeers->getPeerName(chatId.toPeerId()).c_str());
        tooltip_info = QString("Peer Id: ") + QString::fromStdString(chatId.toPeerId().toStdString());
    }

    // is scrollbar at the end?
    QScrollBar *scrollbar = ui->textBrowser->verticalScrollBar();
    bool atEnd = (scrollbar->value() == scrollbar->maximum());

    switch (status) {
    default:
    case RsStatusValue::RS_STATUS_OFFLINE:
        ui->info_Frame->setVisible(true);
        ui->infoLabel->setText(peerName + " " + tr("appears to be Offline.") +"\n" + tr("Messages you send will be delivered after Friend is again Online."));
        break;

    case RsStatusValue::RS_STATUS_INACTIVE:
        ui->info_Frame->setVisible(true);
        ui->infoLabel->setText(peerName + " " + tr("is Idle and may not reply"));
        break;

    case RsStatusValue::RS_STATUS_ONLINE:
        ui->info_Frame->setVisible(false);
        break;

    case RsStatusValue::RS_STATUS_AWAY:
        ui->infoLabel->setText(peerName + " " + tr("is Away and may not reply"));
        ui->info_Frame->setVisible(true);
        break;

    case RsStatusValue::RS_STATUS_BUSY:
        ui->infoLabel->setText(peerName + " " + tr("is Busy and may not reply"));
        ui->info_Frame->setVisible(true);
        break;
    }

    ui->titleLabel->setText(peerName);
    ui->titleLabel->setToolTip(tooltip_info);
#warning inconsistent conversion here
    ui->statusLabel->setText(QString("(%1)").arg(StatusDefs::name((RsStatusValue)status)));

    peerStatus = status;

    if (atEnd) {
        // scroll to the end
        scrollbar->setValue(scrollbar->maximum());
    }

    emit infoChanged(this);
    emit statusChanged(status);

    // Notify all ChatWidgetHolder
    foreach (ChatWidgetHolder *chatWidgetHolder, mChatWidgetHolder) {
        chatWidgetHolder->updateStatus(status);
    }
}

void ChatWidget::updateTitle()
{
	if (chatType() != CHATTYPE_LOBBY) {
		// updateStatus is used
		return;
	}

	ui->titleLabel->setText(RsHtml::plainText(name) + "@" + RsHtml::plainText(title));
}

void ChatWidget::updatePeersCustomStateString(const ChatId& id, const QString& status_string)
{
	if (chatType() != CHATTYPE_PRIVATE )
	{
		return;
	}

	QString status_text;

    if (id.toPeerId() == chatId.toPeerId()) {
		// the peers status string has changed
		if (status_string.isEmpty()) {
			ui->statusMessageLabel->hide();
			ui->titleLabel->setAlignment ( Qt::AlignTop );
			ui->statusLabel->setAlignment ( Qt::AlignTop );

		} else {
			ui->statusMessageLabel->show();
			status_text = RsHtml().formatText(NULL, status_string, RSHTML_FORMATTEXT_EMBED_SMILEYS | RSHTML_FORMATTEXT_EMBED_LINKS);
			ui->statusMessageLabel->setText(status_text);
			ui->titleLabel->setAlignment ( Qt::AlignVCenter );
			ui->statusLabel->setAlignment ( Qt::AlignVCenter );
		}
	}
}

void ChatWidget::updateStatusString(const QString &statusMask, const QString &statusString, bool permanent)
{
	ui->typingLabel->setText(QString(statusMask).arg(tr(statusString.toUtf8()))); // displays info for 5 secs.
    ui->typingPixmapLabel->setPixmap(FilesDefs::getPixmapFromQtResourcePath(":icons/png/typing.png") );

	if (statusString == "is typing...") {
		typing = true;

		emit infoChanged(this);
	}

    if(!permanent)
        QTimer::singleShot(5000, this, SLOT(resetStatusBar())) ;
}

void ChatWidget::setName(const QString &name)
{
	this->name = name;
	updateTitle();
}

void ChatWidget::setTitle(const QString &title)
{
	this->title = title;

	ui->titleLabel->setText(RsHtml::plainText(title));
	updateTitle();

	emit infoChanged(this);
}

bool ChatWidget::setStyle()
{
	if (style.showDialog(window())) {
        PeerSettings->setStyle(chatId, "PopupChatDialog", style);
		return true;
	}

	return false;
}

void ChatWidget::setUseCMark(const bool bUseCMark)
{
	useCMark = bUseCMark;
	ui->cmPreview->setVisible(useCMark);
	updateCMPreview();
}

void ChatWidget::updateCMPreview()
{
	if (!useCMark) return;

	QString message = ui->chatTextEdit->toHtml();
	QString formattedMessage = RsHtml().formatText(ui->cmPreview->document(), message, RSHTML_FORMATTEXT_USE_CMARK);
	ui->cmPreview->setHtml(formattedMessage);
}

void ChatWidget::quote()
{
	QString text = RsHtml::makeQuotedText(ui->textBrowser);

	// The answer goes on a line of its own: a line that starts with the quote is shown as part of the quote.
	ui->chatTextEdit->append(text);
	ui->chatTextEdit->append(QString());
	ui->chatTextEdit->moveCursor(QTextCursor::End);
	ui->chatTextEdit->setFocus();
}

void ChatWidget::dropPlacemark()
{
    ui->textBrowser->moveCursor(QTextCursor::End);       // *append* inserts text at end but with formatting in effect at
    ui->textBrowser->append("----------");               // current cursor position, such as in the middle of a hotlink,
                                                         // which would be strange.  This OTOH inserts text with
                                                         // formatting in effect on the last line, which may be strange
                                                         // or not.
}

void ChatWidget::saveSticker()
{
	QPoint point = ui->actionImport_sticker->data().toPoint();
	QTextCursor cursor = ui->textBrowser->cursorForPosition(point);
	QString filename = QInputDialog::getText(window(), "Import sticker", "Sticker name");
	if(filename.isEmpty()) return;
	filename = Emoticons::importedStickerPath() + "/" + filename + ".png";
	ImageUtil::extractImage(window(), cursor, filename);
}

void ChatWidget::shrinkChatTextEdit(bool shrink_me)
{
	// here and at eventfiltert check
	if (chatType() != CHATTYPE_LOBBY)
		return;
	if (!Settings->getShrinkChatTextEdit()) {
		if (was_shrinked) {
			ui->chatVSplitter->setSizes(_chatvsplitter_saved_size);
		}
		_chatvsplitter_saved_size.clear();
		was_shrinked = false;
	}

	if (Settings->getShrinkChatTextEdit()) {
		if (shrink_me) {
			if (!was_shrinked) {
				_chatvsplitter_saved_size = ui->chatVSplitter->sizes();

				QList<int> shrinked_v_splitter_size = _chatvsplitter_saved_size;
				// #define TEXT_BROWSER ui->chatVSplitter->indexOf(ui->textBrowser)
				#define TEXT_BROWSER 0
				// when you will update the layout one more time change this appropriately
				// #define BELOW_TEXT_BROWSER ui->chatVSplitter->indexOf(ui->chatVSplitter->widget(1))
				#define BELOW_TEXT_BROWSER 1
				int height_diff = shrinked_v_splitter_size[BELOW_TEXT_BROWSER] - ui->chatTextEdit->minimumHeight(); 
				shrinked_v_splitter_size[BELOW_TEXT_BROWSER] = ui->chatTextEdit->minimumHeight();
				shrinked_v_splitter_size[TEXT_BROWSER] += height_diff;
				ui->chatVSplitter->setSizes( shrinked_v_splitter_size );
				#undef TEXT_BROWSER
				#undef BELOW_TEXT_BROWSER
				was_shrinked = true;
			}
		} else { // (!shrink_me)
			if (was_shrinked) {
				// to not shrink/unshrink at every entry into chat
				// when unshrinked state is enough to a browser be scrollable, but shrinked - not
				QScrollBar *scrollbar = ui->textBrowser->verticalScrollBar();
				bool is_scrollbar_at_end = scrollbar->value() == scrollbar->maximum();
				ui->chatVSplitter->setSizes(_chatvsplitter_saved_size);
				if (is_scrollbar_at_end)
					scrollbar->setValue(scrollbar->maximum());
				was_shrinked = false;
			}
		}
	}
}

/* Receipts (distant chat) */

static const int RECEIPT_MARK_SEARCH_BLOCKS = 2000;	// marks are near the end: give up past that many blocks

static QString receiptAnchorName(uint64_t msgId)
{
	return QString("rsreceipt-%1").arg((qulonglong)msgId, 16, 16, QChar('0'));
}

static QString receiptMarkText(bool known, RsChatReceiptKind kind)
{
	if (!known)
		return QString::fromUtf8("\xe2\x80\xa6");	// sent, waiting for the tunnel: "..."
	if (kind == RsChatReceiptKind::READ)
		return QString::fromUtf8("\xe2\x9c\x93\xe2\x9c\x93");	// two check marks
	return QString::fromUtf8("\xe2\x9c\x93");	// delivered: one check mark
}

static QColor receiptMarkColor(bool known, RsChatReceiptKind kind)
{
	if (known && kind == RsChatReceiptKind::READ)
		return QColor("#3d9be9");
	return QColor("#8a8a8a");
}

QString ChatWidget::receiptMarkHtml(uint64_t msgId) const
{
	auto it = mReceiptKinds.find(msgId);	// a receipt may come before the message is shown
	bool known = (it != mReceiptKinds.end());
	RsChatReceiptKind kind = known ? it->second : RsChatReceiptKind::DELIVERED;

	return QString("&nbsp;<span style=\"color:%1\"><a name=\"%2\">%3</a></span>")
	        .arg(receiptMarkColor(known, kind).name(), receiptAnchorName(msgId), receiptMarkText(known, kind));
}

void ChatWidget::setMessageReceipt(const RsChatMsgRef &msgRef, RsChatReceiptKind kind)
{
	if (msgRef.id == 0 || (kind != RsChatReceiptKind::DELIVERED && kind != RsChatReceiptKind::READ))
		return;

	auto it = mReceiptKinds.find(msgRef.id);
	if (it != mReceiptKinds.end() && it->second == RsChatReceiptKind::READ)
		return;	// read stays read, whatever comes late

	if (mReceiptKinds.size() > 10000)
		mReceiptKinds.clear();
	mReceiptKinds[msgRef.id] = kind;

	// Find the mark: the fragments carrying its anchor (two identical messages sent in the same second share it)

	QTextDocument *doc = ui->textBrowser->document();
	QString anchor = receiptAnchorName(msgRef.id);
	QList<QPair<int,int> > marks;
	QList<QTextCharFormat> formats;
	int blocks = 0;

	for (QTextBlock block = doc->lastBlock(); block.isValid() && blocks < RECEIPT_MARK_SEARCH_BLOCKS; block = block.previous(), ++blocks) {
		for (QTextBlock::iterator fit = block.begin(); !fit.atEnd(); ++fit) {
			QTextFragment fragment = fit.fragment();
			if (fragment.isValid() && fragment.charFormat().anchorNames().contains(anchor)) {
				marks.append(qMakePair(fragment.position(), fragment.length()));
				formats.append(fragment.charFormat());
			}
		}
	}

	// From the end of the document backwards, so that a rewrite does not move the marks still to do.
	// The blocks were walked backwards, the fragments of a block forwards: sort the positions first.

	QList<int> order;
	for (int i = 0; i < marks.size(); ++i)
		order.append(i);
	std::sort(order.begin(), order.end(), [&marks](int a, int b) { return marks[a].first > marks[b].first; });

	for (int i : order) {
		QTextCursor cursor(doc);
		cursor.setPosition(marks[i].first);
		cursor.setPosition(marks[i].first + marks[i].second, QTextCursor::KeepAnchor);

		QTextCharFormat format = formats[i];
		format.setForeground(receiptMarkColor(true, kind));
		cursor.insertText(receiptMarkText(true, kind), format);
	}
}

void ChatWidget::flushReadReceipts()
{
	if (mUnreportedReads.empty() || !isActive())
		return;

	rsChats->markChatMessagesRead(chatId, mUnreportedReads);
	mUnreportedReads.clear();
}
