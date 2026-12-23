/*******************************************************************************
 * retroshare-gui/src/util/EmojiImages.cpp                                     *
 *                                                                             *
 * Copyright (C) 2026, Retroshare Team <retroshare.project@gmail.com>          *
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

#include "EmojiImages.h"

#include <QDir>
#include <QGlyphRun>
#include <QHash>
#include <QMutex>
#include <QMutexLocker>
#include <QRegularExpression>
#include <QStringList>
#include <QTextLayout>

static const uint ZERO_WIDTH_JOINER    = 0x200D;
static const uint KEYCAP               = 0x20E3;
static const uint VARIATION_SELECTOR16 = 0xFE0F;
static const int  MAX_EMOJI_LENGTH     = 12;	// in code points

static bool isJoiner(uint c)   { return c == ZERO_WIDTH_JOINER || c == VARIATION_SELECTOR16; }
static bool isSkinTone(uint c) { return c >= 0x1F3FB && c <= 0x1F3FF; }

static uint codePointAt(const QString& text, int pos, int& length)
{
	const QChar c = text.at(pos);

	if (c.isHighSurrogate() && pos + 1 < text.length() && text.at(pos + 1).isLowSurrogate()) {
		length = 2;
		return QChar::surrogateToUcs4(c, text.at(pos + 1));
	}
	length = 1;
	return c.unicode();
}

static QString fromCodePoint(uint c)
{
	if (QChar::requiresSurrogates(c))
		return QString(QChar(QChar::highSurrogate(c))) + QChar(QChar::lowSurrogate(c));
	return QString(QChar(static_cast<ushort>(c)));
}

/* The images are named after the code points of their emoji: 1F1EB-1F1F7.png.
 * The key is the emoji without its joiners. */
static QHash<QString, QString> loadImages()
{
	QHash<QString, QString> images;
	const QRegularExpression name("^[0-9A-Fa-f]{4,5}(-[0-9A-Fa-f]{4,5})*\\.png$");
	const QStringList files = QDir(":/emojione").entryList(QDir::Files);

	for (const QString& file : files) {
		if (!name.match(file).hasMatch())
			continue;

		QString key;
		const QStringList codes = file.left(file.length() - 4).split('-');
		for (const QString& code : codes) {
			const uint c = code.toUInt(nullptr, 16);
			if (!isJoiner(c))
				key += fromCodePoint(c);
		}
		images.insert(key, ":/emojione/" + file);
	}
	return images;
}

/* Asks the text layout, which also looks into the fallback fonts. */
static bool canBeDrawn(uint c)
{
	static QMutex mutex;
	static QHash<uint, bool> known;

	QMutexLocker lock(&mutex);

	const QHash<uint, bool>::const_iterator it = known.constFind(c);
	if (it != known.constEnd())
		return it.value();

	QTextLayout layout(fromCodePoint(c));
	layout.beginLayout();
	layout.createLine();
	layout.endLayout();

	bool drawn = true;
	const QList<QGlyphRun> runs = layout.glyphRuns();
	for (const QGlyphRun& run : runs)
		if (run.glyphIndexes().contains(0u))	// glyph 0 is the square of a missing character
			drawn = false;

	known.insert(c, drawn);
	return drawn;
}

/* End of the HTML tag that starts at pos, or -1 when this '<' is only text. */
static int tagEnd(const QString& html, int pos)
{
	if (pos + 1 >= html.length())
		return -1;

	const QChar first = html.at(pos + 1);
	if (!first.isLetter() && first != '/' && first != '!' && first != '?')
		return -1;

	QChar quote;
	for (int i = pos + 1; i < html.length(); ++i) {
		const QChar c = html.at(i);
		if (!quote.isNull()) {
			if (c == quote)
				quote = QChar();
		} else if (c == '"' || c == '\'') {
			quote = c;
		} else if (c == '>') {
			return i + 1;
		}
	}
	return -1;
}

static bool canStartEmoji(const QString& text, int pos)
{
	const ushort c = text.at(pos).unicode();

	if (c < 0x80)	// keycaps: a digit, # or *, then the keycap mark
		return (text.at(pos).isDigit() || c == '#' || c == '*') && pos + 1 < text.length()
		       && (text.at(pos + 1).unicode() == VARIATION_SELECTOR16 || text.at(pos + 1).unicode() == KEYCAP);

	return c >= 0x203C;	// the first symbol that has an emoji form
}

QString EmojiImages::replaceMissing(const QString& html)
{
	QString result;
	int copied = 0;	// what is before is already in result
	int pos = 0;

	while (pos < html.length()) {
		if (html.at(pos) == '<') {
			const int end = tagEnd(html, pos);
			pos = (end < 0) ? pos + 1 : end;
			continue;
		}
		if (!canStartEmoji(html, pos)) {
			++pos;
			continue;
		}

		static const QHash<QString, QString> images = loadImages();

		// The longest emoji that has an image. Without an image for the skin tone, the one without skin tone is used.
		QString image, key, keyWithoutTone;
		int imageEnd = pos;
		int end = pos;
		int length;
		const uint first = codePointAt(html, pos, length);

		for (int i = 0; i < MAX_EMOJI_LENGTH && end < html.length(); ++i) {
			const uint c = codePointAt(html, end, length);
			end += length;

			if (!isJoiner(c)) {
				key += fromCodePoint(c);
				if (!isSkinTone(c))
					keyWithoutTone += fromCodePoint(c);
			}

			QHash<QString, QString>::const_iterator it = images.constFind(key);
			if (it == images.constEnd())
				it = images.constFind(keyWithoutTone);
			if (it != images.constEnd()) {
				image = it.value();
				imageEnd = end;
			}
		}

		codePointAt(html, pos, length);
		// A digit has a glyph in every font: for a keycap, the mark decides.
		if (image.isEmpty() || canBeDrawn(first < 0x80 ? KEYCAP : first)) {
			pos += length;
			continue;
		}

		result += html.mid(copied, pos - copied) + "<img src=\"" + image + "\"/>";
		pos = copied = imageEnd;
	}

	return copied == 0 ? html : result + html.mid(copied);
}
