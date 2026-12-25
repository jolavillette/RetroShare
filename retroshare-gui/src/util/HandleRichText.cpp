/*******************************************************************************
 * util/HandleRichText.cpp                                                     *
 *                                                                             *
 * Copyright (c) 2010 Thomas Kister    <retroshare.project@gmail.com>          *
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
#include <QApplication>
#include <QTextBrowser>
#include <QtXml>
#include <QBuffer>
#include <QMessageBox>
#include <QTextDocumentFragment>
#include <QFontDatabase>
#include <QFontInfo>
#include <qmath.h>
#include <QUrl>
#include <QRegularExpression>
#include <QRegExp>

#include "HandleRichText.h"
#include "gui/RetroShareLink.h"
#include "util/EmojiImages.h"
#include "util/ObjectPainter.h"
#include "util/imageutil.h"
#include "util/RsQtVersion.h"

#include "util/rsdebug.h"
#include "util/rstime.h"

#ifdef USE_CMARK
//Include for CMark
#include <cmark.h>
#include <cstdlib>
#endif

#include <iostream>

//#define DEBUG_SAVESPACE 1

/**
 * The type of embedding we'd like to do
 */
enum EmbeddedType
{
	Ahref,		///< into <a></a>
	Img			///< into <img/>
};

/**
 * Base class for storing information about a given kind of embedding.
 *
 * Its only constructor is protected so it is impossible to instantiate it, and
 * at the same time derived classes have to provide a type.
 */
class EmbedInHtml
{
protected:
	EmbedInHtml(EmbeddedType newType) : myType(newType) {}

public:
	const EmbeddedType myType;
        QList<QRegExp> myREs;
};

/**
 * This class is used to store information for embedding links into <a></a> tags.
 */
class EmbedInHtmlAhref : public EmbedInHtml
{
public:
	EmbedInHtmlAhref() : EmbedInHtml(Ahref)
	{
		// The following regular expressions for finding URLs in
		// plain text are borrowed from https://regex101.com/r/eR9yG2/4
		//Modified to: (Adding \s to stop when query have space char else don't stop at end.)
		// ((?<=\s)(([a-z0-9.+-]+):)((\/\/)(\/|(((([^\/:@?&#\s]+)(:([^\/@?&#\s]+))?)@)?([^:\/?&#\s]+)(:([1-9][0-9]*))?)(?=[\/#$?]))))(([^#?\s]+)?(\?([^#\s]+))?(#([^\s]+))?([\s])?)
		// regAddress              .||    .|   || |             .| |            . .   .|            .|               ..|         .../regPath    .|  |       . .|          .|     ./
		//  regBef/reChar          .||    .|   || |             .| |            . .   .|            .|               ..|         ...  regPathnam/|  |       . .regHash    /regEnd/har
		//          regScheme      /regGrp5|   || |             .| |            . .   .|            .|               ..|         ../             regSearch  . /
		//                           |regS/ash || |             .| |            . .   .|            .|               ..|         ..                 regQuery/
		//                                 regFileAuthHost      .| |            . .   .|            .|               ..|         ./
		//                                     regAuthHost      .| |            . .   .|            .|               ./regPosLk  /
		//                                      regUserPass     .| |            . .   /regHost      /regPort         /
		//                                        regUser       /| |            . .
		//                                                       regGrp12	     .	/
		//                                                         regPassCharse/
		//
		// to get all group captured.
		// Test patern: " https://user:password@example.com:8080/./api/api/../users/./get/22iohoife.extension?return=name&return=email&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3#test "

		QString regBeforeChar = ""; //"(?<=\\s)";//WARNING, Look Behind not supported by Qt
		QStringList regSchemes;
		//	  regSchemes.append("news:");
		//	  regSchemes.append("telnet:");
		//	  regSchemes.append("nntp:");
		//	  regSchemes.append("file:/");
		regSchemes.append("https?:");
		//	  regSchemes.append("ftps?:");
		//	  regSchemes.append("sftp:");
		//	  regSchemes.append("webcal:");
		regSchemes.append("retroshare:");

		QString regScheme = "(?:" + regSchemes.join(")|(?:") + ")";//2nd Group: "https:" //3rd group inside

		QString regSlash = "(\\/\\/)";//5th Group: "//"

		QString regUser = "([^\\/:@?&#\\s]+)";//10th Group: "user"
		QString regPassCharset = "([^\\/@?&#\\s]+)";//12th Group "password"
		QString regGrp12 = "(:" + regPassCharset + ")?"; // 11th Group: ":password"
		QString regUserPass = "((" + regUser + regGrp12 + ")@)?"; //8th Group: "user:password@" with 9th inside

		QString regHost = "([^:\\/?&#\\s]+)"; //13th Group: "example.com"
		QString regPort = "(:([1-9][0-9]*))?"; //14th Group: ":8080" with 15th inside

		QString regAuthHost = regUserPass + regHost + regPort; //7th Group: "user:password@example.com:8080"
		QString regPosLk = ""; //Positive Lookahead

		QString regFileAuthHost = "(\\/|" + regAuthHost + regPosLk + ")"; //6th Group: "user:password@example.com:8080" Could be "/" with "file:///"
		QString regGrp5 = "(" + regSlash + regFileAuthHost + ")"; //4th Group: "//user:password@example.com:8080"
		QString regAddress = "(" + regBeforeChar + regScheme + regGrp5 + ")"; //1rst Group: "https://user:password@example.com:8080"

		QString regPathName = "([^#?\\s]+)?"; //17th Group: "/./api/api/../users/./get/22iohoife.extension"

		QString regQuery = "([^#\\s]+)"; //19th Group: "return=name&return=email&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3"
		QString regSearch = "(\\?" + regQuery + ")?"; //18th Group: "?return=name&return=email&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3"

		QString regHash = "(#([^\\s]+))?"; //20th Group: "#test" 21th inside
		QString regEndChar = "";//"([\\s])?"; //22th Group: " "
		QString regPath = "(" + regPathName + regSearch + regHash + regEndChar +")"; //16th Group: "/./api/api/../users/./get/22iohoife.extension?return=name&return=email&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3&a[]=3#test"

		QString regUrlPath = regAddress + regPath;

		QStringList regHotLinkFinders;
		regHotLinkFinders.append(regUrlPath);

		while (!regHotLinkFinders.isEmpty()) {
			myREs.append(QRegExp(regHotLinkFinders.takeFirst(), Qt::CaseInsensitive));
		};
	}
};
	  
     
/**
  * This class is used to store information for embedding smileys into <img/> tags.
  *
  * By default the QRegExp the variables are empty, which means it must be
  * filled at runtime, typically when the smileys set is loaded. It can be
  * either done by hand or by using one of the helper methods available.
  *
  * Note: The QHash uses only *one* smiley per key (unlike soon-to-be-upgraded
  * code out there).
  */
class EmbedInHtmlImg : public EmbedInHtml
{
public:
	EmbedInHtmlImg() : EmbedInHtml(Img) {}

	QHash<QString,QString> smileys;
};

/* global instance for embedding emoticons */
static EmbedInHtmlImg defEmbedImg;

/* the first code of each smiley image, e.g. ":beer:" for the image of ":beer:|(B)|(b)" */
static QHash<QString,QString> smileyCodes;

RsHtml::RsHtml()
{
}

void RsHtml::initEmoticons(const QHash<QString, QPair<QVector<QString>, QHash<QString, QString> > >& hash)
{
	//add rules for standard emoticons
	QString genericpattern;
	genericpattern += "(?:^|\\s)(:\\w{1,40}:)(?:$|\\s)|";		//generic rule for :emoji_name:
	genericpattern += "(?:^|\\s)(\\(\\w{1,40}\\))(?:$|\\s)";	//generic rule for (emoji_name)
	QRegExp genericrx(genericpattern);
	genericrx.setMinimal(true);

	QString newRE;
	for(QHash<QString, QPair<QVector<QString>, QHash<QString, QString> > >::const_iterator groupit = hash.begin(); groupit != hash.end(); ++groupit) {
		QHash<QString,QString> group = groupit.value().second;
		for(QHash<QString,QString>::const_iterator it = group.begin(); it != group.end(); ++it)
			foreach(QString smile, it.key().split("|")) {
				if (smile.isEmpty()) {
					continue;
				}
				defEmbedImg.smileys.insert(smile, it.value());
				if (!smileyCodes.contains(it.value()))
					smileyCodes.insert(it.value(), smile);
				//check if smiley is using standard format :new-format: or (old-format) and don't make a new regexp for it
				if(!genericrx.exactMatch(smile)) {
					// add space around smileys
					newRE += "(?:^|\\s)(" + QRegExp::escape(smile) + ")(?:$|\\s)|";
					// explanations:
					//	(?:^|\s)(*smiley*)(?:$|\s)
					//
					//	(?:^|\s) Non-capturing group
					//		1st Alternative: ^
					//			^ assert position at start of the string
					//		2nd Alternative: \s
					//			\s match any white space character [\r\n\t\f ]
					//
					//	1st Capturing group (*smiley*)
					//		*smiley* matches the characters *smiley* literally (case sensitive)
					//
					//	(?:$|\s) Non-capturing group
					//		1st Alternative: $
					//			$ assert position at end of the string
					//		2nd Alternative: \s
					//			\s match any white space character [\r\n\t\f ]

					/*
			 * TODO
			 * a better version is:
			 * (?<=^|\s)(*smile*)(?=$|\s) using the lookbehind/lookahead operator instead of non-capturing groups.
			 * This solves the problem that spaces are matched, too (see workaround in RsHtml::embedHtml)
			 * This is not supported by Qt4!
			 */
				}
			}
	}

	QRegExp emojimatcher(newRE + genericpattern);
	emojimatcher.setMinimal(true);
	defEmbedImg.myREs.append(emojimatcher);
}

/**
 * @brief smileyCode: The text code of a smiley image, the first one of its
 *        codes (":beer:" for the image of ":beer:", "(B)" and "(b)").
 * @param imageName: the image source of the smiley, such as :/emojione/1F37A.png
 * @return the code, empty when the image is not a smiley
 */
QString RsHtml::smileyCode(const QString &imageName)
{
	return smileyCodes.value(imageName);
}

bool RsHtml::canReplaceAnchor(QDomDocument &/*doc*/, QDomElement &/*element*/, const RetroShareLink &link)
{
	switch (link.type()) {
	case RetroShareLink::TYPE_UNKNOWN:
	case RetroShareLink::TYPE_FILE:
	case RetroShareLink::TYPE_PERSON:
	case RetroShareLink::TYPE_FORUM:
	case RetroShareLink::TYPE_CHANNEL:
	case RetroShareLink::TYPE_SEARCH:
	case RetroShareLink::TYPE_MESSAGE:
	case RetroShareLink::TYPE_EXTRAFILE:
	case RetroShareLink::TYPE_PRIVATE_CHAT:
	case RetroShareLink::TYPE_PUBLIC_MSG:
	case RetroShareLink::TYPE_POSTED:
	case RetroShareLink::TYPE_IDENTITY:
	case RetroShareLink::TYPE_FILE_TREE:
	case RetroShareLink::TYPE_CHAT_ROOM:
		// not yet implemented
		break;

	case RetroShareLink::TYPE_CERTIFICATE:
		return true;
	}

	return false;
}

void RsHtml::anchorTextForImg(QDomDocument &/*doc*/, QDomElement &/*element*/, const RetroShareLink &link, QString &text)
{
	text = link.niceName();
}

void RsHtml::anchorStylesheetForImg(QDomDocument &/*doc*/, QDomElement &/*element*/, const RetroShareLink &link, QString &styleSheet)
{
	switch (link.type()) {
	case RetroShareLink::TYPE_UNKNOWN:
	case RetroShareLink::TYPE_FILE:
	case RetroShareLink::TYPE_PERSON:
	case RetroShareLink::TYPE_FORUM:
	case RetroShareLink::TYPE_CHANNEL:
	case RetroShareLink::TYPE_SEARCH:
	case RetroShareLink::TYPE_MESSAGE:
	case RetroShareLink::TYPE_EXTRAFILE:
	case RetroShareLink::TYPE_PRIVATE_CHAT:
	case RetroShareLink::TYPE_PUBLIC_MSG:
	case RetroShareLink::TYPE_POSTED:
	case RetroShareLink::TYPE_IDENTITY:
	case RetroShareLink::TYPE_FILE_TREE:
	case RetroShareLink::TYPE_CHAT_ROOM:
		// not yet implemented
		break;

	case RetroShareLink::TYPE_CERTIFICATE:
		styleSheet = "QPushButton{ border-image: url(:/images/btn_blue.png) ;border-width: 4;padding: 0px 6px;font-size: 12pt;color: white;} QPushButton:hover{ border-image: url(:/images/btn_blue_hover.png) ;}";
		break;
	}
}

void RsHtml::replaceAnchorWithImg(QDomDocument &doc, QDomElement &element, QTextDocument *textDocument, const RetroShareLink &link)
{
	if (!textDocument) {
		return;
	}

	if (!link.valid()) {
		return;
	}

	if (element.childNodes().length() != 1) {
		return;
	}

	if (!canReplaceAnchor(doc, element, link)) {
		return;
	}

	// The text of a certificate button needs the certificate parsed again
	ChatTiming timing("link button", link.radix().size());
	timing.note("link type " + std::to_string(link.type()));

	QString imgText;
	anchorTextForImg(doc, element, link, imgText);
	timing.lap("nice name");

	QString styleSheet;
	anchorStylesheetForImg(doc, element, link, styleSheet);

	QDomNode childNode = element.firstChild();


	/* build resource name */
	QString resourceName = QString("%1_%2.png").arg(link.type()).arg(imgText);

	if (!textDocument->resource(QTextDocument::ImageResource, QUrl(resourceName)).isValid()) {
		/* draw a button on a pixmap */
		QPixmap pixmap;
		ObjectPainter::drawButton(imgText, styleSheet, pixmap);

		/* add the image to the resource cache of the text document */
		textDocument->addResource(QTextDocument::ImageResource, QUrl(resourceName), QVariant(pixmap));
		timing.lap("button drawn");
	}
	else
		timing.lap("button cached");

	element.removeChild(childNode);

	/* replace text of the anchor with <img> */
	QDomElement img = doc.createElement("img");
	img.setAttribute("src", resourceName);

	element.appendChild(img);
}

// A paragraph is split when it holds at least this many <br> as direct children.
static const int MIN_LINE_BREAKS_TO_SPLIT = 50;

// The style attribute with the declarations added at its end, where they win.
static QString withStyle(QString style, const QString &added)
{
	style = style.trimmed();
	while (style.endsWith(';'))
		style = style.left(style.size() - 1).trimmed();

	return style.isEmpty() ? added : style + "; " + added;
}

// Makes the paragraph an empty line, written the way Qt writes one, when it
// shows nothing (no text but blanks, no image): Qt drops a paragraph holding
// only empty elements, and the line would be lost.
static void keepEmptyLine(QDomDocument &doc, QDomElement &paragraph)
{
	if (!paragraph.text().trimmed().isEmpty() || !paragraph.elementsByTagName("img").isEmpty())
		return;

	while (paragraph.hasChildNodes())
		paragraph.removeChild(paragraph.firstChild());

	paragraph.setAttribute("style", withStyle(paragraph.attribute("style"), "-qt-paragraph-type:empty"));
	paragraph.appendChild(doc.createElement("br"));
}

// Number of <br> among the direct children of the element.
static int lineBreakCount(const QDomElement &element)
{
	int breaks = 0;
	for (QDomNode child = element.firstChild(); !child.isNull(); child = child.nextSibling())
		if (child.isElement() && child.toElement().tagName().toLower() == "br")
			++breaks;

	return breaks;
}

// See RsHtml::splitLongParagraphs(). Returns true when a paragraph was split.
static bool splitLongParagraphs(QDomDocument &doc, QDomElement &currentElement)
{
	bool split = false;

	for (QDomNode node = currentElement.firstChild(); !node.isNull(); node = node.nextSibling()) {
		if (!node.isElement())
			continue;

		QDomElement element = node.toElement();
		if (element.tagName().toLower() != "p") {
			split = splitLongParagraphs(doc, element) || split;
			continue;
		}

		if (lineBreakCount(element) < MIN_LINE_BREAKS_TO_SPLIT)
			continue;

		// Each line goes into a copy of the paragraph inserted before it; the
		// paragraph itself keeps the last line. The first part keeps the top
		// margin of the paragraph, the last one its bottom margin.
		const QString style = element.attribute("style");
		bool first = true;

		while (true) {
			QDomNode lineBreak = element.firstChild();
			while (!lineBreak.isNull() && !(lineBreak.isElement() && lineBreak.toElement().tagName().toLower() == "br"))
				lineBreak = lineBreak.nextSibling();

			if (lineBreak.isNull())
				break;

			QDomElement part = element.cloneNode(false).toElement();
			part.setAttribute("style", withStyle(style, first ? "margin-bottom:0px" : "margin-top:0px; margin-bottom:0px"));
			first = false;

			while (element.firstChild() != lineBreak)
				part.appendChild(element.firstChild());	// moves it
			element.removeChild(lineBreak);

			keepEmptyLine(doc, part);
			currentElement.insertBefore(part, element);
		}

		element.setAttribute("style", withStyle(style, "margin-top:0px"));
		keepEmptyLine(doc, element);
		split = true;
	}

	return split;
}

// The same on the whole document. A text made of one paragraph alone has it as
// its root element, which has no parent to take the parts: when that paragraph
// is long, it is first put into <html><body>, the way Qt writes a text.
static bool splitLongParagraphs(QDomDocument &doc)
{
	QDomElement root = doc.documentElement();
	if (root.tagName().toLower() != "p")
		return splitLongParagraphs(doc, root);

	if (lineBreakCount(root) < MIN_LINE_BREAKS_TO_SPLIT)
		return false;

	QDomElement html = doc.createElement("html");
	QDomElement body = doc.createElement("body");
	doc.replaceChild(html, root);
	html.appendChild(body);
	body.appendChild(root);

	return splitLongParagraphs(doc, body);
}

QString RsHtml::splitLongParagraphs(const QString &html)
{
	if (html.count(QLatin1String("<br"), Qt::CaseInsensitive) < MIN_LINE_BREAKS_TO_SPLIT)
		return html;

	QDomDocument doc;
	if (!doc.setContent(html)) {
		// Not XML (HTML entities, unclosed tags): Qt reads it and writes it as
		// XML. This document is never shown, so it is not laid out.
		QTextDocument textDoc;
		textDoc.setHtml(html);
		QString xml = textDoc.toHtml();
		xml.remove(0, xml.indexOf("<"));
		if (!doc.setContent(xml))
			return html;
	}

	if (!::splitLongParagraphs(doc))
		return html;

	return doc.toString(-1);
}

void RsHtml::filterEmbeddedImages(QDomDocument &doc, QDomElement &currentElement)
{
	QDomNodeList children = currentElement.childNodes();
	for(uint index = 0; index < (uint)children.length(); index++) {
		QDomNode node = children.item(index);
		if(node.isElement()) {
			QDomElement element = node.toElement();
			if(element.tagName().toLower() == "img") {
				if(element.hasAttribute("src")) {
					QString src = element.attribute("src");
					// Do not allow things in the image source, except these:
					// :/          internal resource		needed for emotes
					// data:image  base64 embedded image	needed for stickers
					if(!src.startsWith(":/") && !src.startsWith("data:image", Qt::CaseInsensitive)) {
						element.setAttribute("src", ":/images/imageblocked_24.png");
					}
				}
			}
			filterEmbeddedImages(doc, element);
		}
	}
}

namespace {

/* What the link pass of formatText spends its time on, added to its
 * CHAT-TIMING line: embedHtml fills it while formatText points to it. */
struct LinkPassTiming
{
	int textNodes = 0;
	qint64 textNs = 0;       ///< text nodes: searches, links found, new nodes
	int found = 0;           ///< links found in the text
	int anchors = 0;         ///< links the message already had as <a>
	qint64 linkNs = 0;       ///< RetroShareLink, its title and QUrl, all links
	qint64 slowestNs = 0;
	int slowestType = -2;    ///< RetroShareLink type; -1 web link; -2 not known
	bool slowestAnchor = false;

	void link(qint64 ns, int type, bool anchor)
	{
		if(anchor) ++anchors; else ++found;
		linkNs += ns;
		if(ns <= slowestNs) return;
		slowestNs = ns;
		slowestType = type;
		slowestAnchor = anchor;
	}

	std::string text() const
	{
		std::ostringstream out;
		out.setf(std::ios::fixed);
		out.precision(2);
		out << "link pass: " << textNodes << " text nodes " << textNs / 1e6 << " ms, "
		    << found << " links found, " << anchors << " anchors, links " << linkNs / 1e6 << " ms";
		if(found + anchors > 0)
			out << ", slowest " << slowestNs / 1e6 << " ms (" << (slowestAnchor ? "anchor" : "found")
			    << ", type " << slowestType << ")";
		return out.str();
	}
};

thread_local LinkPassTiming* linkPassTiming = nullptr;

/// Times a part of the link pass, only while formatText asks for it
class LinkPassClock
{
public:
	explicit LinkPassClock(bool on) : mOn(on && linkPassTiming) { if(mOn) mClock.start(); }
	bool on() const { return mOn; }
	qint64 ns() const { return mOn ? mClock.nsecsElapsed() : 0; }
private:
	bool mOn;
	QElapsedTimer mClock;
};

} // namespace

int RsHtml::indexInWithValidation(const QRegExp &rx, const QString &text, EmbedInHtml &embedInfos, int pos)
{
	if(embedInfos.myType != Img) return rx.indexIn(text, pos);

	const EmbedInHtmlImg& embedImg = static_cast<const EmbedInHtmlImg&>(embedInfos);

	/* The generic rules also match text that is not a smiley, "(2853)" or
	 * ":word:". Such a match is skipped by searching again from just after
	 * where it starts: a search from anywhere before that finds it again. */
	int index;
	while((index = rx.indexIn(text, pos)) != -1) {
		if(embedImg.smileys.contains(rx.cap(0).trimmed()))
			return index;
		pos = index + 1;
	}
	return -1;
}

/**
 * Parses a DOM tree and replaces text by HTML tags.
 * The tree is traversed depth-first, but only through children of Element type
 * nodes. Any other kind of node is terminal.
 *
 * If the node is of type Text, its data is checked against the user-provided
 * regular expression(s). If there is a match, the text is cut in three parts: the
 * preceding part that will be inserted before, the part to be replaced, and the
 * following part which will be itself checked against the regular expression.
 *
 * The part to be replaced is sent to a user-provided functor that will create
 * the necessary embedding and return a new Element node to be inserted.
 *
 * @param[in] doc The whole DOM tree, necessary to create new nodes
 * @param[in,out] currentElement The current node (which is of type Element)
 * @param[in] embedInfos The regular expression(s) and the type of embedding to use
 */
void RsHtml::embedHtml(QTextDocument *textDocument, QDomDocument& doc, QDomElement& currentElement, EmbedInHtml& embedInfos, ulong flag)
{
	QDomNodeList children = currentElement.childNodes();
	for(uint index = 0; index < (uint)children.length(); index++) {
		QDomNode node = children.item(index);
		if(node.isElement()) {
			// child is an element, we skip it if it's an <a> tag
			QDomElement element = node.toElement();
			if(element.tagName().toLower() == "head") {
				// skip it
			} else if(element.tagName().toLower() == "style") {
				// skip it
			} else if (embedInfos.myType == Img && (element.tagName().toLower() == "pre" || element.tagName().toLower() == "tt" || element.tagName().toLower() == "code")) {
				// code is shown as typed: no smileys in it, "(b)" or ":D" stay text
			} else if (element.tagName().toLower() == "a") {
				// skip it
				if (embedInfos.myType == Ahref) {
					LinkPassClock anchorClock(true);

					// but add title if not available
					if (element.attribute("title").isEmpty()) {
						RetroShareLink link(element.attribute("href"));
						if (link.valid()) {
							QString title;
							{
								ChatTiming titleTiming("link title", link.radix().size());	// a certificate is parsed for it
								title = link.title();
							}
							if (!title.isEmpty()) {
								element.setAttribute("title", title);
							}
							if (textDocument && (flag & RSHTML_FORMATTEXT_REPLACE_LINKS)) {
								replaceAnchorWithImg(doc, element, textDocument, link);
							}
						}
						else
						{
							QUrl url(element.attribute("href"));
							if(url.isValid())
							{
								QString title = url.host();
								if (!title.isEmpty()) {
									element.setAttribute("title", title);
								}
								if (textDocument && (flag & RSHTML_FORMATTEXT_REPLACE_LINKS)) {
									replaceAnchorWithImg(doc, element, textDocument, url);
								}
							}
						}
					} else {
						if (textDocument && (flag & RSHTML_FORMATTEXT_REPLACE_LINKS)) {
							RetroShareLink link(element.attribute("href"));
							if (link.valid()) {
								replaceAnchorWithImg(doc, element, textDocument, link);
							}
						}
					}

					if (anchorClock.on()) {
						// the type only of a slow one: parsing it again costs
						const qint64 ns = anchorClock.ns();
						int type = -2;
						if (ns > 5000000) {
							RetroShareLink probed(element.attribute("href"));
							type = probed.valid() ? static_cast<int>(probed.type()) : -1;
						}
						linkPassTiming->link(ns, type, true);
					}
				}
			} else {
				embedHtml(textDocument, doc, element, embedInfos, flag);
			}
		}
		else if(node.isText()) {
          LinkPassClock textClock(embedInfos.myType == Ahref);

          // child is a text, we parse it
          QString tempText = node.toText().data();
          for (int patNdx = 0; patNdx < embedInfos.myREs.size(); ++patNdx) {
            QRegExp myRE = embedInfos.myREs.at(patNdx);
            if(myRE.pattern().length() == 0)	// we'll get stuck with an empty regexp
                return;

			int nextPos = 0;
			if((nextPos = indexInWithValidation(myRE, tempText, embedInfos)) == -1)
				continue;

			// there is at least one link inside, we start replacing
			int currentPos = 0;
			do {
				// if nextPos == 0 it means the text begins by a link
				if(nextPos > 0) {
					QDomText textPart = doc.createTextNode(tempText.mid(currentPos, nextPos - currentPos));
					currentElement.insertBefore(textPart, node);
					index++;
				}

				// inserted tag
				QDomElement insertedTag;
				switch(embedInfos.myType) {
					case Ahref:
							{
								insertedTag = doc.createElement("a");
								insertedTag.setAttribute("href", myRE.cap(0));
								insertedTag.appendChild(doc.createTextNode(myRE.cap(0)));

								LinkPassClock linkClock(true);
								RetroShareLink link(myRE.cap(0));
								if (link.valid()) {
									QString title;
									{
										ChatTiming titleTiming("link title", link.radix().size());	// a certificate is parsed for it
										title = link.title();
									}
									if (!title.isEmpty()) {
										insertedTag.setAttribute("title", title);
									}

									if (textDocument && (flag & RSHTML_FORMATTEXT_REPLACE_LINKS)) {
										replaceAnchorWithImg(doc, insertedTag, textDocument, link);
									}
								}
								else
								{
									QUrl url(myRE.cap(0));
									if(url.isValid())
									{
										QString title = url.host();
										if (!title.isEmpty()) {
											insertedTag.setAttribute("title", title);
										}
										if (textDocument && (flag & RSHTML_FORMATTEXT_REPLACE_LINKS)) {
											replaceAnchorWithImg(doc, insertedTag, textDocument, url);
										}
									}
								}

								if (linkClock.on())
									linkPassTiming->link(linkClock.ns(), link.valid() ? static_cast<int>(link.type()) : -1, false);
							}
							break;
					case Img:
							{
								insertedTag = doc.createElement("img");
								const EmbedInHtmlImg& embedImg = static_cast<const EmbedInHtmlImg&>(embedInfos);
								// myRE.cap(0) may include spaces at the end/beginning -> trim!
								insertedTag.setAttribute("src", embedImg.smileys[myRE.cap(0).trimmed()]);
								/*
								 * NOTE
								 * Trailing spaces are matched, too. This leads to myRE.matchedLength() being incorrect.
								 * This hack reduces nextPos by one so that the new value of currentPos is calculated corretly.
								 * This is needed to match multiple smileys since the leading whitespace in front of a smiley is required!
								 *
								 * This can be avoided by using Qt5 (see comment in RsHtml::initEmoticons)
								 *
								 * NOTE
								 * Preceding spaces are also matched and removed.
								 */
								if(myRE.cap(0).endsWith(' '))
									nextPos--;
							}
							break;
				}

				currentElement.insertBefore(insertedTag, node);
				index++;

				currentPos = nextPos + myRE.matchedLength();
			} while((nextPos = indexInWithValidation(myRE, tempText, embedInfos, currentPos)) != -1);

			// text after the last link, only if there's one, don't touch the index
			// otherwise decrement the index because we're going to remove node
			if(currentPos < tempText.length()) {
				QDomText textPart = doc.createTextNode(tempText.mid(currentPos));
				currentElement.insertBefore(textPart, node);
			}
			else
				index--;

			currentElement.removeChild(node);
            break;
            // We'd better not expect that
            // subsequent hotlink patterns
            // wouldn't also match replacements
            // we've already made.  They might, so
            // skip 'em to be safe.
		  };

          if (textClock.on()) {
              ++linkPassTiming->textNodes;
              linkPassTiming->textNs += textClock.ns();
          }
		}
	}
}


/* Gives element and all its descendants the colour as an inline style, which
 * wins over class rules, and drops the color attribute of <font>. */
static void setTextColor(QDomElement &element, const QString &color)
{
	QStringList declarations;
	foreach (const QString &declaration, element.attribute("style").split(';')) {
		if (declaration.trimmed().isEmpty()
		    || declaration.section(':', 0, 0).trimmed().compare("color", Qt::CaseInsensitive) == 0) {
			continue;
		}
		declarations << declaration.trimmed();
	}
	declarations << "color:" + color;
	element.setAttribute("style", declarations.join(";") + ";");

	if (element.tagName().compare("font", Qt::CaseInsensitive) == 0) {
		element.removeAttribute("color");
	}

	for (QDomElement child = element.firstChildElement(); !child.isNull(); child = child.nextSiblingElement()) {
		setTextColor(child, color);
	}
}

/* QTextEdit saves a link as <a href><span style="color:..."> with the link
 * colour of the author's palette, and that colour wins over the reader's
 * palette: pure blue links from a light theme are nearly invisible on a dark
 * one. Every link of the text takes the given colour instead. */
static void colorLinks(QDomElement &element, const QString &color)
{
	for (QDomElement child = element.firstChildElement(); !child.isNull(); child = child.nextSiblingElement()) {
		if (child.tagName().compare("a", Qt::CaseInsensitive) == 0
		    && child.hasAttribute("href")
		    && !child.attribute("href").startsWith("hidden:")) {
			setTextColor(child, color);
		} else {
			colorLinks(child, color);
		}
	}
}

/**
 * Save space and tab out of bracket that XML loose.
 * The spaces and tabs that start a text become no-break spaces, which the XML
 * parser keeps. Inside a text, every space that follows a space or a no-break
 * space becomes &#160; too: HTML merges a run of spaces into one, and text
 * aligned with spaces would lose its columns. The first space of such a run
 * stays a normal space, where a line can wrap.
 *
 * @param[in] text The text to save space.
 * @return Text with space saved.
 */
static QString saveSpace(const QString text)
{
	QString savedSpaceText=text;
	bool outBrackets=false, echapChar=false;
	QString keyName = "";
	bool getKeyName = false;
	bool firstOutBracket = false;
	bool afterSpace = false;

	for(int i=0;i<savedSpaceText.length();i++){
		QChar cursChar=savedSpaceText.at(i);
		
		if(getKeyName || (!outBrackets && keyName.isEmpty())){
			if((cursChar==QLatin1Char(' ')) || (cursChar==QLatin1Char('>'))) {
				getKeyName=keyName.isEmpty();
			} else {
				keyName.append(cursChar.toLower());
			}
		}

		if(cursChar==QLatin1Char(' ') && outBrackets && afterSpace && !firstOutBracket && (keyName!="style")) {
			// A space that follows a space inside a text
			savedSpaceText.replace(i, 1, "&#160;"); i+= 5;
		} else if(cursChar==QLatin1Char('>'))         {
			if(!echapChar && i>0) {outBrackets=true; firstOutBracket=true;}
 		} else if(cursChar==QLatin1Char('\t')) {
			if(outBrackets && firstOutBracket && (keyName!="style")) { savedSpaceText.replace(i, 1, "&#160;&#160;"); i+= 11; }
		} else if(cursChar==QLatin1Char(' '))  {
			if(outBrackets && firstOutBracket && (keyName!="style")) { savedSpaceText.replace(i, 1, "&#160;"); i+= 5; }
		} else if(cursChar==QChar(0xA0))  {
			if(outBrackets && firstOutBracket && (keyName!="style")) { savedSpaceText.replace(i, 1, "&#160;"); i+= 5; }
		} else if(cursChar==QLatin1Char('<'))  {
			if(!echapChar) {outBrackets=false; getKeyName=true; keyName.clear();}
		} else firstOutBracket=false;
		echapChar=(cursChar==QLatin1Char('\\'));
		afterSpace=(cursChar==QLatin1Char(' ') || cursChar==QChar(0xA0));

	}
#ifdef DEBUG_SAVESPACE
	RsDbg() << __PRETTY_FUNCTION__ << "Text to save:" << std::endl
	        << text.toStdString() << std::endl
	        << "---------------------- Saved Text:" << std::endl
	        << savedSpaceText.toStdString() << std::endl;
#endif

	return savedSpaceText;
}

/**
 * Keep one occurrence of an attribute written twice in a start tag, which XML
 * rejects. QTextDocument::toHtml() writes two style attributes on a list item
 * whose character format differs from the document default. The values of a
 * repeated style attribute are joined; for other attributes the first one
 * wins, as in HTML.
 */
static QString mergeRepeatedAttributes(const QString &xml)
{
	static const QRegularExpression tagExp(QStringLiteral("<[A-Za-z][^<>]*>"));
	static const QRegularExpression attributeExp(QStringLiteral("\\s([^\\s=/>]+)\\s*=\\s*(\"[^\"]*\"|'[^']*')"));

	struct Attribute { int start; int end; QString name; QString value; bool repeated; };

	QString result;
	int copied = 0;
	QRegularExpressionMatchIterator tags = tagExp.globalMatch(xml);
	while (tags.hasNext()) {
		const QRegularExpressionMatch tag = tags.next();
		const QString tagText = tag.captured();

		QVector<Attribute> attributes;
		QHash<QString, int> firstIndex;
		bool repeated = false;
		QRegularExpressionMatchIterator it = attributeExp.globalMatch(tagText);
		while (it.hasNext()) {
			const QRegularExpressionMatch match = it.next();
			const QString quoted = match.captured(2);
			Attribute attribute = { static_cast<int>(match.capturedStart()), static_cast<int>(match.capturedEnd()),
			                        match.captured(1), quoted.mid(1, quoted.size() - 2), false };
			const auto first = firstIndex.constFind(attribute.name);
			if (first == firstIndex.constEnd()) {
				firstIndex.insert(attribute.name, attributes.size());
			} else {
				attribute.repeated = repeated = true;
				if (attribute.name.compare(QLatin1String("style"), Qt::CaseInsensitive) == 0) {
					QString &style = attributes[first.value()].value;
					if (!style.trimmed().isEmpty() && !style.trimmed().endsWith(QLatin1Char(';')))
						style += QLatin1Char(';');
					style += attribute.value;
				}
			}
			attributes.append(attribute);
		}
		if (!repeated)
			continue;

		result += xml.mid(copied, tag.capturedStart() - copied);
		int position = 0;
		for (const Attribute &attribute : attributes) {
			result += tagText.mid(position, attribute.start - position);
			if (!attribute.repeated) {
				const QChar quote = attribute.value.contains(QLatin1Char('"')) ? QLatin1Char('\'') : QLatin1Char('"');
				result += QLatin1Char(' ') + attribute.name + QLatin1Char('=') + quote + attribute.value + quote;
			}
			position = attribute.end;
		}
		result += tagText.mid(position);
		copied = tag.capturedEnd();
	}
	if (copied == 0)
		return xml;

	result += xml.mid(copied);
	return result;
}

/**
 * Remove from Qt rich text what an XML parser rejects: characters that XML
 * forbids, the HTML entity &nbsp; and repeated attributes.
 */
static QString toWellFormedXml(const QString &html)
{
	QString xml;
	xml.reserve(html.size());
	for (int i = 0; i < html.size(); ++i) {
		const QChar c = html.at(i);
		if (c.isHighSurrogate() && i + 1 < html.size() && html.at(i + 1).isLowSurrogate()) {
			xml += c;
			xml += html.at(++i);
			continue;
		}
		const uint u = c.unicode();
		if ((u >= 0x20 && !c.isSurrogate() && u != 0xFFFE && u != 0xFFFF) || u == 0x9 || u == 0xA || u == 0xD)
			xml += c;
	}
	xml.replace(QLatin1String("&nbsp;"), QLatin1String("&#160;"));

	return mergeRepeatedAttributes(xml);
}

/**
 * Parse Qt rich text into @p doc. On an XML error QDomDocument keeps only
 * what it parsed before the error, so the text is made well-formed first.
 */
static bool setHtmlContent(QDomDocument &doc, const QString &html)
{
	return static_cast<bool>(doc.setContent(toWellFormedXml(html)));
}

QString RsHtml::formatText(QTextDocument *textDocument, const QString &text, ulong flag, const QColor &backgroundColor, qreal desiredContrast, int desiredMinimumFontSize)
{
	if (flag == 0 || text.isEmpty()) {
		// nothing to do
		return text;
	}

	ChatTiming timing("formatText", text.size());
	timing.note((flag & RSHTML_FORMATTEXT_USE_CMARK) ? "CMark" : "no CMark");
	QString formattedText=text;
	//remove the white space before the first tag, that makes doc.setContent() fail; any other text there is part of the message
	int firstTag = text.indexOf("<");
	if (firstTag > 0 && text.left(firstTag).trimmed().isEmpty())
		formattedText.remove(0,firstTag);
	// Save Space and Tab because doc loose it.
	formattedText=saveSpace(formattedText);

	timing.lap("prepare");
#ifdef USE_CMARK
	if (flag & RSHTML_FORMATTEXT_USE_CMARK) {
		// Transform html to plain text
		QTextBrowser textBrowser;
		textBrowser.setHtml(text);
		formattedText = textBrowser.toPlainText();
		// Parse CommonMark. Drop raw HTML and javascript:/file: links like
		// cmark >= 0.29 does by default (the bundled cmark 0.28 keeps them).
		int options = CMARK_OPT_DEFAULT | CMARK_OPT_VALIDATE_UTF8;
#ifdef CMARK_OPT_SAFE
		options |= CMARK_OPT_SAFE;
#endif
		cmark_parser *parser = cmark_parser_new(options);
		// The length is in bytes of the UTF-8 text, not in QChars: with the
		// QString length any non ASCII message was cut short.
		const QByteArray utf8 = formattedText.toUtf8();
		cmark_parser_feed(parser, utf8.constData(), static_cast<size_t>(utf8.size()));
		cmark_node *document = cmark_parser_finish(parser);
		cmark_parser_free(parser);
		char *result = cmark_render_html(document, options);
		// Get result as html
		formattedText = QString::fromUtf8(result);
		//Clean: the rendered string was leaked for every message. cmark allocates
		// it with calloc()/realloc() and is linked statically (libcmark_static), so
		// free() is the matching call. cmark_get_default_mem_allocator() does not
		// exist in the bundled cmark 0.28.
		free(result);
		cmark_node_free(document);
		//Get document formed HTML
		textBrowser.setHtml(formattedText);
		formattedText=textBrowser.toHtml();
	}
#endif
	timing.lap("cmark");

	QDomDocument doc;
	if (!setHtmlContent(doc, formattedText)) {

		// convert text with QTextDocument
		QTextDocument textDoc;
		if (Qt::mightBeRichText(formattedText))
			textDoc.setHtml(formattedText);
		else
			textDoc.setPlainText(text);

		formattedText=textDoc.toHtml();
		formattedText.remove(0,formattedText.indexOf("<"));
		formattedText=saveSpace(formattedText);

		if (!setHtmlContent(doc, formattedText)) {
			// Show the whole text without its formatting rather than the
			// part parsed before the error.
			textDoc.setPlainText(textDoc.toPlainText());
			formattedText=textDoc.toHtml();
			formattedText.remove(0,formattedText.indexOf("<"));
			formattedText=saveSpace(formattedText);
			setHtmlContent(doc, formattedText);
		}
	}

	timing.lap("parse");
	QDomElement body = doc.documentElement();
	if ((flag & RSHTML_FORMATTEXT_SPLIT_LONG_PARAGRAPHS) && ::splitLongParagraphs(doc))
		body = doc.documentElement();	// a paragraph alone is put into <html><body>
	filterEmbeddedImages(doc, body);	// This should be first, becuse it should not overwrite embedded custom smileys
	timing.lap("images");
	if (flag & RSHTML_FORMATTEXT_EMBED_SMILEYS) {
		embedHtml(textDocument, doc, body, defEmbedImg, flag);
	}
	timing.lap("smileys");
	LinkPassTiming linkPass;
	linkPassTiming = &linkPass;
	if (flag & RSHTML_FORMATTEXT_EMBED_LINKS) {
		EmbedInHtmlAhref defEmbedAhref;
		embedHtml(textDocument, doc, body, defEmbedAhref, flag);

		QString linkColor = QApplication::palette().color(QPalette::Link).name();
		if (flag & RSHTML_FORMATTEXT_FIX_COLORS) {
			RsHtml::findBestColor(linkColor, backgroundColor, desiredContrast);
		}
		colorLinks(body, linkColor);
	}

	timing.lap("links");
	linkPassTiming = nullptr;
	if (flag & RSHTML_FORMATTEXT_EMBED_LINKS)
		timing.note(linkPass.text());

	formattedText = doc.toString(-1);  // -1 removes any annoying carriage return misinterpreted by QTextEdit

	timing.lap("serialize");
	if (flag & RSHTML_OPTIMIZEHTML_MASK) {
		optimizeHtml(formattedText, flag, backgroundColor, desiredContrast, desiredMinimumFontSize);
	}
	timing.lap("optimize");

	if (flag & RSHTML_FORMATTEXT_EMBED_SMILEYS)
		formattedText = EmojiImages::replaceMissing(formattedText);

	return formattedText;
}

static void findElements(QDomDocument& doc, QDomElement& currentElement, const QString& nodeName, const QString& nodeAttribute, QStringList &elements)
{
	if(nodeName.isEmpty()) {
		return;
	}

	QDomNodeList children = currentElement.childNodes();
	for (uint index = 0; index < (uint)children.length(); index++) {
		QDomNode node = children.item(index);
		if (node.isElement()) {
			QDomElement element = node.toElement();
			if (QString::compare(element.tagName(), nodeName, Qt::CaseInsensitive) == 0) {
				if (nodeAttribute.isEmpty()) {
					// use text
					elements.append(element.text());
				} else {
					QString attribute = element.attribute(nodeAttribute);
					if (attribute.isEmpty() == false) {
						elements.append(attribute);
					}
				}
				continue;
			}
			findElements(doc, element, nodeName, nodeAttribute, elements);
		}
	}
}

bool RsHtml::findAnchors(const QString &text, QStringList& urls)
{
	QDomDocument doc;
	if (!setHtmlContent(doc, text)) {
		// convert text with QTextBrowser
		QTextBrowser textBrowser;
		textBrowser.setText(text);
		setHtmlContent(doc, textBrowser.toHtml());
	}

	QDomElement body = doc.documentElement();
	findElements(doc, body, "a", "href", urls);

	return true;
}

static void removeElement(QDomElement& parentElement, QDomElement& element)
{
	QDomNodeList children = element.childNodes();
	while (children.length() > 0) {
		QDomNode childElement = element.removeChild(children.item(children.length() - 1));
		parentElement.insertAfter(childElement, element);
	}
	parentElement.removeChild(element);
}

static qreal linearizeColorComponent(qreal v)
{
	if (v <= 0.03928) return v/12.92;
	else return pow((v+0.055)/1.055, 2.4);
}

static qreal getRelativeLuminance(const QColor &c)
{
	qreal r = linearizeColorComponent(c.redF()) * 0.2126;
	qreal g = linearizeColorComponent(c.greenF()) * 0.7152;
	qreal b = linearizeColorComponent(c.blueF()) * 0.0722;
	return r+g+b;
}

/**
 * @brief Compute the contrast between two relative luminances.
 *        See: http://www.w3.org/TR/2012/NOTE-WCAG20-TECHS-20120103/G18
 * @param lum1, lum2 Relative luminances returned by getRelativeLuminance().
 * @return Contrast between 1 and 21.
 */
static qreal getContrastRatio(qreal lum1, qreal lum2)
{
	if (lum2 > lum1) {
		qreal t = lum1;
		lum1 = lum2;
		lum2 = t;
	}
	return (lum1+0.05)/(lum2+0.05);
}

/**
 * @brief Find a color with the same hue that provides the desired contrast with bglum.
 * @param[in,out] val Name of the original color. Will be modified.
 * @param bglum Background's relative luminance as returned by getRelativeLuminance().
 * @param desiredContrast Contrast to get.
 */
static void findBestColor(QString &val, qreal bglum, qreal desiredContrast)
{
#if QT_VERSION < 0x040600
	// missing methods on class QColor
	Q_UNUSED(val);
	Q_UNUSED(bglum);
	Q_UNUSED(desiredContrast);
#else
	// Change text color to get a good contrast with the background
	QColor c(val);
	qreal lum = ::getRelativeLuminance(c);

	// Keep text color darker/brighter than the bg if possible
	qreal lowContrast = ::getContrastRatio(bglum, 0.0);
	qreal highContrast = ::getContrastRatio(bglum, 1.0);
	bool searchDown = (lum <= bglum && lowContrast >= desiredContrast)
		|| (lum > bglum && highContrast < desiredContrast && lowContrast >= highContrast);

	// There's no such thing as too much contrast on a bright background,
	// but on a dark background it creates haloing which makes text hard to read.
	// So we enforce desired contrast when the bg is dark.

	if (!searchDown || ::getContrastRatio(lum, bglum) < desiredContrast) {
		// Bisection search of the correct "lightness" to get the desired contrast
		qreal minl = searchDown ? 0.0 : bglum;
		qreal maxl = searchDown ? bglum : 1.0;
		do {
			QColor d = c;
			qreal midl = (minl+maxl)/2.0;
			d.setHslF(c.hslHueF(), c.hslSaturationF(), midl);
			qreal lum = ::getRelativeLuminance(d);
			if ((::getContrastRatio(lum, bglum) < desiredContrast) ^ searchDown ) {
				minl = midl;
			}
			else {
				maxl = midl;
			}
		} while (maxl - minl > 0.01);
		// Keep the bound that gives the contrast: the darker one when searching down, the lighter one
		// when searching up (the other bound is the last lightness found too close to the background).
		c.setHslF(c.hslHueF(), c.hslSaturationF(), searchDown ? minl : maxl);
		val = c.name();
	}
#endif // QT_VERSION < 0x040600
}

/**
 * @brief optimizeHtml: Optimize HTML Text in DomDocument to reduce size
 * @param doc: QDomDocument containing Text to optimize
 * @param currentElement: Current element optimized
 * @param stylesList: List where to save all differents styles used in text
 * @param knownStyle: List of known styles
 */
static void optimizeHtml(QDomDocument& doc
                       , QDomElement& currentElement
                       , QHash<QString, QStringList> &stylesList
                       , QHash<QString, QString> &knownStyle)
{
	if (doc.documentElement().namedItem("style").toElement().attributeNode("RSOptimized").isAttr()) {
		//Already optimized only get StyleList
		QDomElement styleElem = doc.documentElement().namedItem("style").toElement();
		if (!styleElem.isElement()) return; //Not an element so a bad message.
		QDomAttr styleAttr = styleElem.attributeNode("RSOptimized");
		if (!styleAttr.isAttr()) return;  //Not an attribute so a bad message.
		QString version = styleAttr.value();
		if (version == "v2") {

			QStringList allStyles = styleElem.text().split('}');
			foreach (QString style, allStyles){
				QStringList pair = style.split('{');
				if (pair.length()!=2) return; //Malformed style list so a bad message or last item.
				QString keyvalue = pair.at(1);
				keyvalue.replace(";","");
				QStringList classUsingIt(pair.at(0).split(','));
				QStringList exported ;
				foreach (QString keyVal, classUsingIt) {
					if(!keyVal.trimmed().isEmpty()) {
						exported.append(keyVal.trimmed().replace(".",""));
					}
				}

				stylesList.insert(keyvalue, exported);
			}
		}

		return;
	}

	if (currentElement.tagName().toLower() == "html") {
		// change <html> to <span>
		currentElement.setTagName("span");
	}

	QDomNode styleNode;
	bool addBR = false;

	QDomNodeList children = currentElement.childNodes();
	for (uint index = 0; index < (uint)children.length(); ) {
		QDomNode node = children.item(index);
		if (node.isElement()) {
			QDomElement element = node.toElement();
			styleNode = node.attributes().namedItem("style");

			// not <p>
			if (addBR && element.tagName().toLower() != "p") {
				// add <br> after a removed <p> but not before a <p>
				QDomElement elementBr = doc.createElement("br");
				currentElement.insertBefore(elementBr, element);
				addBR = false;
				++index;
			}

			// <body>
			if (element.tagName().toLower() == "body") {
				if (element.attributes().length() == 0) {
					// remove <body> without attributes
					removeElement(currentElement, element);
					// no ++index;
					continue;
				}
				// change <body> to <span>
				element.setTagName("span");
			}

			// <head>
			if (element.tagName().toLower() == "head") {
				// remove <head>
				currentElement.removeChild(node);
				// no ++index;
				continue;
			}

			//hidden text in a
			if (element.tagName().toLower() == "a") {
				if(element.hasAttribute("href")){
					QString href = element.attribute("href", "");
					if(href.startsWith("hidden:")){
						//this text should be hidden and appear in title
						//we need this trick, because QTextEdit doesn't export the title attribute
						QString title = href.remove(0, QString("hidden:").length());
						QString text = element.text();
						element.setTagName("span");
						element.removeAttribute("href");
						QDomNodeList c = element.childNodes();
						for(int i = 0; i < c.count(); i++){
							element.removeChild(c.at(i));
						};
						element.setAttribute(QString("title"), title);
						QDomText textnode = doc.createTextNode(text);
						element.appendChild(textnode);
					}
				}
			}

			// iterate children
			optimizeHtml(doc, element, stylesList, knownStyle);

			// <p>
			if (element.tagName().toLower() == "p") {
				// <p style="...">
				if (styleNode.isAttr()) {
					QString style = styleNode.toAttr().value().simplified().trimmed();
					style.replace("margin-top:0px; margin-bottom:0px; margin-left:0px; margin-right:0px;", "margin:0px 0px 0px 0px;");
					style.replace("; ", ";");
					if (style == "margin:0px 0px 0px 0px;-qt-block-indent:0;text-indent:0px;"
					    || style.startsWith("-qt-paragraph-type:empty;margin:0px 0px 0px 0px;-qt-block-indent:0;text-indent:0px;")) {

						if (addBR) {
							// add <br> after a removed <p> but not before a removed <p>
							QDomElement elementBr = doc.createElement("br");
							currentElement.insertBefore(elementBr, element);
							++index;
						}
						// remove Qt standard <p> or empty <p>
						index += element.childNodes().length();
						removeElement(currentElement, element);
						// do not add extra <br> after empty paragraph, the paragraph already contains one
						addBR = ! style.startsWith("-qt-paragraph-type:empty");
						continue;
					}

				}
				addBR = false;
			}
			// Compress style attribute
			if (styleNode.isAttr()) {
				QDomAttr styleAttr = styleNode.toAttr();
				QString style = styleAttr.value().simplified().trimmed();
				style.replace("margin-top:0px; margin-bottom:0px; margin-left:0px; margin-right:0px;", "margin:0px 0px 0px 0px;");
				style.replace("; ", ";");

				QString className = knownStyle.value(style);
				if (className.isEmpty()) {
					// Create a new class
					className = QString("S%1").arg(knownStyle.count());
					knownStyle.insert(style, className);

					// Now add this for each attribute values. Only the spaces around the
					// property name and around its value go: a value keeps its own spaces
					// (font-family:'Courier New', margin:0px 0px 0px 0px).
					QStringList styles = style.split(';');
					foreach (QString pair, styles) {
						const int colon = pair.indexOf(':');
						if (colon >= 0) {
							pair = pair.left(colon).trimmed() + QLatin1Char(':') + pair.mid(colon + 1).trimmed();
						} else {
							pair = pair.trimmed();
						}
						if (!pair.isEmpty()) {
							QStringList& stylesListItem = stylesList[pair];
							
							//Add the new class to this value
							stylesListItem.push_back(className);
						}
					}
				}
				style.clear();

				node.attributes().removeNamedItem("style");
				styleNode.clear();

				if (!className.isEmpty()) {
					QDomNode classNode = doc.createAttribute("class");
					classNode.setNodeValue(className);
					node.attributes().setNamedItem(classNode);
				}
			}
		}
		++index;
	}
}

/**
 * @brief localFixedFamily: The fixed-pitch font family of this machine.
 * @return the family of the system fixed font, or of the font drawn for the
 *         generic monospace family, empty when neither is fixed-pitch.
 */
static QString localFixedFamily()
{
	static const QString family = [] {
		QFontInfo info(QFontDatabase::systemFont(QFontDatabase::FixedFont));
		if (!info.fixedPitch()) {
			QFont font(QStringLiteral("monospace"));
			font.setStyleHint(QFont::Monospace);
			info = QFontInfo(font);
		}
		return info.fixedPitch() ? info.family() : QString();
	}();
	return family;
}

/**
 * @brief fixedFontFamilies: Make a fixed-pitch font-family value draw a
 *        fixed-pitch font on a machine that does not have its first family.
 * Qt's rich text tries the families of a list in their order, but only the
 * installed ones: a generic family that is not first is not resolved, so
 * 'Menlo',monospace draws the proportional default font where Menlo is
 * missing. A value is fixed-pitch when it ends with the generic monospace (the
 * sender's mark) or when its first family is drawn fixed-pitch here. Such a
 * value gets, before the generic monospace, the family drawn here for its first
 * family when that one is fixed-pitch, else this machine's fixed-pitch family.
 * Other values are returned unchanged.
 * @param val: font-family value of a style, such as 'Menlo' or 'Menlo',monospace
 * @return the font-family value to use
 */
static QString fixedFontFamilies(const QString &val)
{
	const QString generic = QStringLiteral("monospace");

	const QStringList items = val.split(',');
	QStringList families;
	for (const QString &item : items) {
		QString family = item.trimmed();
		if (family.length() >= 2 && (family.startsWith('\'') || family.startsWith('"')) && family.endsWith(family.at(0))) {
			family = family.mid(1, family.length() - 2).trimmed();
		}
		families.append(family);
	}

	const bool marked = families.size() > 1 && items.last().trimmed() == generic;
	if (marked) {
		families.removeLast();
	}
	if (families.first().isEmpty()) {
		return val;
	}

	const QFontInfo first{QFont(families.first())};
	if (!marked && !first.fixedPitch()) {
		return val;
	}

	const QString fallback = first.fixedPitch() ? first.family() : localFixedFamily();
	if (!fallback.isEmpty() && !families.contains(fallback, Qt::CaseInsensitive)) {
		families.append(fallback);
	}

	QStringList value;
	for (const QString &family : families) {
		if (family.isEmpty()) {
			continue;
		}
		const QChar quote = family.contains('\'') ? '"' : '\'';
		value.append(quote + family + quote);
	}
	value.append(generic);
	return value.join(',');
}

/**
 * @brief styleCreate: Add styles filtered in QDomDocument.
 * @param doc: QDomDocument containing all text formatted
 * @param stylesList: List of all styles recognized
 * @param flag: Bitfield of RSHTML_FORMATTEXT_* constants (they must be part of
 *             RSHTML_OPTIMIZEHTML_MASK).
 * @param bglum: Luminance background color of the widget where the text will be
 *                        displayed. Needed only if RSHTML_FORMATTEXT_FIX_COLORS
 *                        is passed inside flag.
 * @param desiredContrast: Minimum contrast between text and background color,
 *                        between 1 and 21.
 * @param desiredMinimumFontSize: Minimum font size.
 */
static void styleCreate(QDomDocument& doc
                        , QHash<QString, QStringList>& stylesList
                        , unsigned int flag
                        , qreal bglum
                        , qreal desiredContrast
                        , int desiredMinimumFontSize)
{
	QDomElement styleElem;
	do{
		if (doc.documentElement().namedItem("style").toElement().attributeNode("RSOptimized").isAttr()) {
			QDomElement ele = doc.documentElement().namedItem("style").toElement();
			//Remove child before filter
			if (!ele.isElement()) break; //Not an element so a bad message.
			QDomAttr styleAttr = ele.attributeNode("RSOptimized");
			if (!styleAttr.isAttr()) break; //Not an attribute so a bad message.
			QString version = styleAttr.value();
			if (version == "v2") {
				styleElem = ele;
			}
		}
	}while (false); //for break

	if(!styleElem.isElement()) {
		styleElem = doc.createElement("style");
		// Creation of Style class list: <style type="text/css">
		QDomAttr styleAttr;
		styleAttr = doc.createAttribute("type");
		styleAttr.setValue("text/css");
		styleElem.attributes().setNamedItem(styleAttr);
		QDomAttr optAttr;
		optAttr = doc.createAttribute("RSOptimized");
		optAttr.setValue("v2");
		styleElem.attributes().setNamedItem(optAttr);
		if (flag & RSHTML_FORMATTEXT_NO_EMBED) {
			QDomAttr noEmbedAttr;
			noEmbedAttr = doc.createAttribute("NoEmbed");
			noEmbedAttr.setValue("true");
			styleElem.attributes().setNamedItem(noEmbedAttr);
		}
		if (flag & RSHTML_FORMATTEXT_USE_CMARK) {
			QDomAttr cMarkAttr;
			cMarkAttr = doc.createAttribute("CMark");
			cMarkAttr.setValue("true");
			styleElem.attributes().setNamedItem(cMarkAttr);
		}
	}

	while(styleElem.childNodes().count()>0) {
		styleElem.removeChild(styleElem.firstChild());
	}

	QString style = "";

	QHashIterator<QString, QStringList> it(stylesList);
	while(it.hasNext()) {
		it.next();
		const QStringList& classUsingIt ( it.value()) ;
		bool first = true;
		QString classNames = "";
		foreach(QString className, classUsingIt) {
			if (!className.trimmed().isEmpty()) {
				classNames += QString(first?".":",.") + className;// + " ";
				first = false;
			}
		}

		QStringList keyvalue = it.key().split(':');
		if (keyvalue.length() == 2) {
			QString key = keyvalue.at(0).trimmed();
			QString val = keyvalue.at(1).trimmed();

			if (key == "font-size") {
				QRegExp re("(\\d+)(\\D*)");
				if (re.indexIn(val) != -1) {
					bool ok; int iVal = re.cap(1).toInt(&ok);
					if (ok && (iVal < desiredMinimumFontSize)) {
						val = QString::number(desiredMinimumFontSize) + re.cap(2);
					}
				}
			}
			if ((flag & RSHTML_FORMATTEXT_REMOVE_FONT_FAMILY && key == "font-family") ||
				(flag & RSHTML_FORMATTEXT_REMOVE_FONT_SIZE && key == "font-size") ||
				(flag & RSHTML_FORMATTEXT_REMOVE_FONT_WEIGHT && key == "font-weight") ||
				(flag & RSHTML_FORMATTEXT_REMOVE_FONT_STYLE && key == "font-style")) {
				continue;
			}

			if (key == "font-family") {
				val = fixedFontFamilies(val);
			}

			if (flag & RSHTML_FORMATTEXT_REMOVE_COLOR) {
				if (key == "color") {
					continue;
				}
			} else if (flag & RSHTML_FORMATTEXT_FIX_COLORS) {
				if (key == "color") {
					findBestColor(val, bglum, desiredContrast);
				}
			}

			if (flag & (RSHTML_FORMATTEXT_REMOVE_COLOR | RSHTML_FORMATTEXT_FIX_COLORS)) {
				if (key == "background" || key == "background-color") {
					// Remove background color because if we change the text color,
					// it can become unreadable on the original background.
					// Also, FIX_COLORS is intended to display text on the default
					// background color of the operating system.
					continue;
				}
			}

			//.S1 .S2 .S4 {font-family:'Sans';}
			style += classNames + "{" + key + ":" + val + ";}";
		} else {
			style += classNames + "{" + it.key() + ";}\n";
		}
	}

	QDomText styleText = doc.createTextNode(style);
	styleElem.appendChild(styleText);

	//Create a Body element to be trunk, and doc could open it.
	QDomElement trunk = doc.createElement("body");
	trunk.appendChild(styleElem);
	while (!doc.firstChild().isNull()){
		trunk.appendChild(doc.firstChild().cloneNode());
		doc.removeChild(doc.firstChild());
	}
	doc.appendChild(trunk);

}

void RsHtml::optimizeHtml(QTextEdit *textEdit, QString &text, unsigned int flag /*= 0*/)
{
	// Plain text has no place for these two marks, which the receiver reads in the style tag.
	const bool hasMarks = flag & (RSHTML_FORMATTEXT_NO_EMBED | RSHTML_FORMATTEXT_USE_CMARK);

	if (!hasMarks && textEdit->toHtml() == QTextDocument(textEdit->toPlainText()).toHtml()) {
		text = textEdit->toPlainText();
		//std::cerr << "Optimized text to " << text.length() << " bytes , instead of " << textEdit->toHtml().length() << std::endl;
		return;
	}

	text = textEdit->toHtml();

		//std::cerr << "Optimized text from " << text.length() << " bytes , into " ;

	optimizeHtml(text, flag);

        //std::cerr << text.length() << " bytes" << std::endl;
}

/**
 * @brief Make an HTML document smaller by removing useless stuff.
 *        Can also change the text color to make it more readable.
 * @param[in,out] text HTML document.
 * @param flag Bitfield of RSHTML_FORMATTEXT_* constants (they must be part of
 *             RSHTML_OPTIMIZEHTML_MASK).
 * @param backgroundColor Background color of the widget where the text will be
 *                        displayed. Needed only if RSHTML_FORMATTEXT_FIX_COLORS
 *                        is passed inside flag.
 * @param desiredContrast Minimum contrast between text and background color,
 *                        between 1 and 21.
 * @param desiredMinimumFontSize Minimum font size.
 */
void RsHtml::optimizeHtml(QString &text, unsigned int flag /*= 0*/
                          , const QColor &backgroundColor /*= Qt::white*/
                          , qreal desiredContrast /*= 1.0*/
                          , int desiredMinimumFontSize /*=10*/
                          )
{

	// remove doctype
	text.remove(QRegularExpression("<!DOCTYPE[^>]*>"));
	//remove all prepend char that make doc.setContent() fail
	text.remove(0,text.indexOf("<"));
	// Save Space and Tab because doc loose it.
	text=saveSpace(text);

	QDomDocument doc;
	if (!setHtmlContent(doc, text)) {
		return;
	}

	QDomElement body = doc.documentElement();
    
	QHash<QString, QStringList> stylesList;
	QHash<QString, QString> knownStyle;

	::optimizeHtml(doc, body, stylesList, knownStyle);
	::styleCreate(doc, stylesList, flag, ::getRelativeLuminance(backgroundColor), desiredContrast, desiredMinimumFontSize);
	text = doc.toString(-1);
	// A character reference rather than the raw character: the receiver's
	// saveSpace() turns a raw no-break space that follows a tag into &nbsp;,
	// which a receiver without toWellFormedXml() fails to parse.
	text.replace(QChar(0xA0), QLatin1String("&#160;"));

//	std::cerr << "Optimized text to " << text.length() << " bytes , instead of " << originalLength << std::endl;
}

QString RsHtml::toHtml(QString text, bool realHtml)
{
	// replace "\n" from the optimized html with "<br>"
	text.replace("\n", "<br>");
	if (!realHtml) {
		return text;
	}

	QTextDocument doc;
	doc.setHtml(text);
	return doc.toHtml();
}

/** Loads image and converts image to embedded image HTML fragment **/
bool RsHtml::makeEmbeddedImage(const QString &fileName, QString &embeddedImage, const int maxPixels, const int maxBytes, const QString &cssClass)
{
	QImage image;

	if (image.load (fileName) == false) {
		fprintf (stderr, "RsHtml::makeEmbeddedImage() - image \"%s\" can't be load\n", fileName.toLatin1().constData());
		return false;
	}
    return RsHtml::makeEmbeddedImage(image, embeddedImage, maxPixels, maxBytes, cssClass);
}

/** Converts image to embedded image HTML fragment **/
bool RsHtml::makeEmbeddedImage(const QImage &originalImage, QString &embeddedImage, const int maxPixels, const int maxBytes, const QString &cssClass)
{
	rstime::RsScopeTimer s("Embed image");
	QImage opt;
    return ImageUtil::optimizeSizeHtml(embeddedImage, originalImage, opt, maxPixels, maxBytes, cssClass);
}

QString RsHtml::plainText(const QString &text)
{
#if QT_VERSION >= QT_VERSION_CHECK(5,0,0)
	return text.toHtmlEscaped();
#else
	return Qt::escape(text);
#endif
}

QString RsHtml::plainText(const std::string &text)
{
#if QT_VERSION >= QT_VERSION_CHECK(5,0,0)
	return QString::fromUtf8(text.c_str()).toHtmlEscaped();
#else
	return Qt::escape(QString::fromUtf8(text.c_str()));
#endif
}

QString RsHtml::makeQuotedText(RSTextBrowser *browser)
{
	QString text = browser->textCursor().selection().toPlainText();
	if(text.length() == 0)
	{
		text = browser->toPlainText();
	}
	QStringList sl = text.split(QRegularExpression("[\r\n]"),QtSkipEmptyParts);
	text = sl.join("\n> ");
	text.replace("\n> >","\n>>"); // Don't add space for already quotted lines.
	text.replace(QChar(QChar::ObjectReplacementCharacter)," ");//Char used when image on text.
	QString quote = (text.left(1) == ">") ? QString(">") : QString("> ");
	return quote + text;
}

void RsHtml::insertSpoilerText(QTextCursor cursor)
{
	QString hiddentext = cursor.selection().toPlainText();
	if(hiddentext.isEmpty()) return;
	QString publictext = "*SPOILER*";

	QString encoded = hiddentext;
	encoded = encoded.replace(QChar('\"'), QString("&quot;"));
	encoded = encoded.replace(QChar('\''), QString("&apos;"));
	encoded = encoded.replace(QChar('<'), QString("&lt;"));
	encoded = encoded.replace(QChar('>'), QString("&gt;"));
	encoded = encoded.replace(QChar('&'), QString("&amp;"));

	QString html = QString("<a href=\"hidden:%1\" title=\"%1\">%2</a>").arg(encoded, publictext);
	cursor.insertHtml(html);
}

void RsHtml::findBestColor(QString &val, const QColor &backgroundColor /*= Qt::white*/, qreal desiredContrast /*= 1.0*/)
{
	::findBestColor(val, ::getRelativeLuminance(backgroundColor), desiredContrast);
}


/* Thread CPU time and page faults for the CHAT-TIMING lines (gui/chat/ChatTiming.h).
 * Last in the file: <windows.h> brings macros that no code below can meet. */
#ifdef _WIN32
#	ifndef NOMINMAX
#		define NOMINMAX
#	endif
#	ifndef WIN32_LEAN_AND_MEAN
#		define WIN32_LEAN_AND_MEAN
#	endif
#	include <windows.h>
#	include <psapi.h>     // PROCESS_MEMORY_COUNTERS only: the call is looked up
#	if defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)
#		include <intrin.h> // __rdtsc
#		define CHAT_TIMING_CYCLES
#	endif
#else
#	include <sys/resource.h>
#	include <time.h>
#	ifdef __linux__
#		include <fcntl.h>
#		include <unistd.h>
#		include <cstdlib>
#		include <cstring>
#	endif
#endif

#ifdef __linux__
/* The "some" total of an open PSI file (/proc/pressure/...) in microseconds,
 * -1 if unknown: one pread per reading. */
static qint64 psiSomeTotalUs(int fd)
{
	if(fd < 0) return -1;
	char text[256];
	const ssize_t n = pread(fd, text, sizeof(text) - 1, 0);
	if(n <= 0) return -1;
	text[n] = 0;
	// "some avg10=0.00 avg60=0.00 avg300=0.00 total=123\n" first
	const char* total = strstr(text, "total=");
	const char* newline = strchr(text, '\n');
	if(!total || (newline && total > newline)) return -1;
	return static_cast<qint64>(strtoll(total + 6, nullptr, 10));
}
#endif

qint64 ChatTiming::threadCpuNs()
{
#ifdef _WIN32
	FILETIME created, exited, kernel, user;
	if(!GetThreadTimes(GetCurrentThread(), &created, &exited, &kernel, &user)) return 0;
	const auto hundredNs = [](const FILETIME& t) {
		return (static_cast<qint64>(t.dwHighDateTime) << 32) | t.dwLowDateTime;
	};
	return (hundredNs(kernel) + hundredNs(user)) * 100;
#else
	timespec now;
	if(clock_gettime(CLOCK_THREAD_CPUTIME_ID, &now) != 0) return 0;
	return static_cast<qint64>(now.tv_sec) * 1000000000 + now.tv_nsec;
#endif
}

ChatTiming::Sample ChatTiming::sample()
{
	Sample s{0, 0, 0, 0};
#ifdef CHAT_TIMING_CYCLES
	/* The CPU time of a thread only moves by clock ticks of about 15.6 ms: the
	 * cycles of the thread are exact. Thread and idle cycles are counted with
	 * the time stamp counter, read here to turn them into time. */
	ULONG64 cycles = 0;
	if(!QueryThreadCycleTime(GetCurrentThread(), &cycles))
	{
		s.cpu = threadCpuNs();
		return s;
	}
	static const ULONG processors = [] {
		SYSTEM_INFO info;
		GetSystemInfo(&info);
		return info.dwNumberOfProcessors;
	}();
	ULONG64 idle[64]; // one processor group at most: else the idle share stays unknown
	ULONG size = static_cast<ULONG>((processors < 64 ? processors : 64) * sizeof(ULONG64));
	if(!QueryIdleProcessorCycleTime(&size, idle))
		size = 0;
	s.cpu = static_cast<qint64>(cycles);
	s.tsc = static_cast<qint64>(__rdtsc());
	s.cpus = static_cast<int>(size / sizeof(ULONG64));
	for(int i = 0; i < s.cpus; ++i) s.idle += static_cast<qint64>(idle[i]);
#else
	s.cpu = threadCpuNs();
#endif
#ifdef __linux__
	rusage usage;
	if(getrusage(RUSAGE_THREAD, &usage) == 0)
	{
		s.sleeps = usage.ru_nvcsw;
		s.minorFaults = usage.ru_minflt;
	}
	static const int memoryFd = open("/proc/pressure/memory", O_RDONLY | O_CLOEXEC);
	static const int ioFd = open("/proc/pressure/io", O_RDONLY | O_CLOEXEC);
	s.memoryStallUs = psiSomeTotalUs(memoryFd);
	s.ioStallUs = psiSomeTotalUs(ioFd);
#endif
	return s;
}

qint64 ChatTiming::pageFaults()
{
#ifdef _WIN32
	using GetMemoryInfoFn = BOOL (WINAPI*)(HANDLE, PPROCESS_MEMORY_COUNTERS, DWORD);
	// kernel32 export since Windows 7: no psapi.dll to link
	static const GetMemoryInfoFn getMemoryInfo = reinterpret_cast<GetMemoryInfoFn>(
	        reinterpret_cast<void*>(GetProcAddress(GetModuleHandleW(L"kernel32.dll"),
	                                               "K32GetProcessMemoryInfo")));
	PROCESS_MEMORY_COUNTERS counters;
	ZeroMemory(&counters, sizeof(counters));
	counters.cb = sizeof(counters);
	if(!getMemoryInfo || !getMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters))) return 0;
	return counters.PageFaultCount;
#else
	rusage usage;
#	ifdef RUSAGE_THREAD
	if(getrusage(RUSAGE_THREAD, &usage) != 0) return 0;
#	else
	if(getrusage(RUSAGE_SELF, &usage) != 0) return 0;
#	endif
	return usage.ru_majflt;
#endif
}

const char* ChatTiming::pageFaultsLabel()
{
#ifdef _WIN32
	return "page faults of the process";
#elif defined(RUSAGE_THREAD)
	return "hard faults of the thread";
#else
	return "hard faults of the process";
#endif
}
