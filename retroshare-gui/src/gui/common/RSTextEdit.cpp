/*******************************************************************************
 * retroshare-gui/src/gui/common/RSTextEdit.cpp                                *
 *                                                                             *
 * Copyright (C) 2014 RetroShare Team <retroshare.project@gmail.com>           *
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
#include <QMimeData>
#include <QPainter>
#include <QTextBlock>
#include <QTextCursor>
#include <QTextDocument>
#include <QTextDocumentFragment>
#include <QTextFrame>
#include <QTextTable>

#include <vector>

#include "RSTextEdit.h"

RSTextEdit::RSTextEdit(QWidget *parent)
    : QTextEdit(parent), mDropPastedColors(false)
{
}

void RSTextEdit::setDropPastedColors(bool drop)
{
	if (mDropPastedColors == drop)
		return;

	mDropPastedColors = drop;

	if (drop)
		connect(this, &QTextEdit::textChanged, this, &RSTextEdit::resetFormatWhenEmpty);
	else
		disconnect(this, &QTextEdit::textChanged, this, &RSTextEdit::resetFormatWhenEmpty);
}

void RSTextEdit::resetFormatWhenEmpty()
{
	// An emptied document keeps, at the cursor, the format of the text that was deleted:
	// the next text, even pasted as plain text, would take its colours.
	if (document()->isEmpty() && currentCharFormat() != QTextCharFormat())
		setCurrentCharFormat(QTextCharFormat());
}

/* Removes the text and background colours of a document: frames, table cells, blocks and
 * characters. Links take the palette's link colour, other text takes textBrush (none: the
 * editor's own text colour). */
static void dropColors(QTextDocument& doc, const QBrush& textBrush)
{
	std::vector<QTextFrame*> frames(1, doc.rootFrame());

	for (size_t i = 0; i < frames.size(); ++i) {
		QTextFrame *frame = frames[i];

		QTextFrameFormat frameFormat = frame->frameFormat();
		if (frameFormat.hasProperty(QTextFormat::BackgroundBrush)) {
			frameFormat.clearBackground();
			frame->setFrameFormat(frameFormat);
		}

		if (QTextTable *table = qobject_cast<QTextTable*>(frame)) {
			for (int row = 0; row < table->rows(); ++row) {
				for (int column = 0; column < table->columns(); ++column) {
					QTextTableCell cell = table->cellAt(row, column);
					QTextCharFormat cellFormat = cell.format();
					if (cellFormat.hasProperty(QTextFormat::BackgroundBrush)) {
						cellFormat.clearBackground();
						cell.setFormat(cellFormat);
					}
				}
			}
		}

		const QList<QTextFrame*> children = frame->childFrames();
		frames.insert(frames.end(), children.begin(), children.end());
	}

	auto clean = [&textBrush](QTextCharFormat format) {
		format.clearBackground();
		if (format.isAnchor())
			format.setForeground(QApplication::palette().link());
		else if (textBrush.style() != Qt::NoBrush)
			format.setForeground(textBrush);
		else
			format.clearForeground();
		return format;
	};

	// Read everything first: changing a format can merge fragments under an iterator.
	struct Range { int start; int end; QTextCharFormat format; };
	std::vector<Range> ranges;
	std::vector<int> blockStarts;

	for (QTextBlock block = doc.begin(); block.isValid(); block = block.next()) {
		blockStarts.push_back(block.position());

		for (QTextBlock::iterator it = block.begin(); !it.atEnd(); ++it) {
			const QTextFragment fragment = it.fragment();
			if (fragment.isValid())
				ranges.push_back({ fragment.position(), fragment.position() + fragment.length(), clean(fragment.charFormat()) });
		}
	}

	for (int start : blockStarts) {
		QTextCursor cursor(&doc);
		cursor.setPosition(start);

		QTextBlockFormat blockFormat = cursor.blockFormat();
		if (blockFormat.hasProperty(QTextFormat::BackgroundBrush)) {
			blockFormat.clearBackground();
			cursor.setBlockFormat(blockFormat);
		}
		cursor.setBlockCharFormat(clean(cursor.blockCharFormat()));
	}

	for (const Range& range : ranges) {
		QTextCursor cursor(&doc);
		cursor.setPosition(range.start);
		cursor.setPosition(range.end, QTextCursor::KeepAnchor);
		cursor.setCharFormat(range.format);
	}
}

void RSTextEdit::insertFromMimeData(const QMimeData *source)
{
	QString html;

	if (mDropPastedColors && source != nullptr && acceptRichText()) {
		// Same choice of flavour as QTextEdit
		if (source->hasFormat("application/x-qrichtext"))
			html = QString::fromUtf8(source->data("application/x-qrichtext"));
		else if (source->hasHtml())
			html = source->html();
	}

	if (html.isEmpty()) {
		QTextEdit::insertFromMimeData(source);
		return;
	}

	// Colours copied from another program or another theme (black text from a light page,
	// a dark background) are unreadable here: the text keeps its other formats only.
	QTextDocument doc;
	doc.setHtml(html);

	const QTextCharFormat typing = currentCharFormat();
	dropColors(doc, typing.hasProperty(QTextFormat::ForegroundBrush) ? typing.foreground() : QBrush());

	QTextCursor cursor = textCursor();
	cursor.insertFragment(QTextDocumentFragment(&doc));
	setTextCursor(cursor);
	ensureCursorVisible();
}

#if QT_VERSION < 0x050200
void RSTextEdit::setPlaceholderText(const QString &text)
{
	mPlaceholderText = text;
	viewport()->repaint();
}

void RSTextEdit::paintEvent(QPaintEvent *event)
{
	QTextEdit::paintEvent(event);

	if (!mPlaceholderText.isEmpty() && document()->isEmpty()) {
		QWidget *vieportWidget = viewport();
		QPainter painter(vieportWidget);

		QPen pen = painter.pen();
		QColor color = pen.color();
		color.setAlpha(128);
		pen.setColor(color);
		painter.setPen(pen);

		const int margin = int(document()->documentMargin());
		painter.drawText(viewport()->rect().adjusted(margin, margin, -margin, -margin), Qt::AlignTop | Qt::TextWordWrap, mPlaceholderText);
	}
}
#endif
