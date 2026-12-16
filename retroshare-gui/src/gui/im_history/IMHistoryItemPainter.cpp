/*******************************************************************************
 * retroshare-gui/src/gui/im_history/ImHistoryItemPainter.cpp                  *
 *                                                                             *
 * Copyright (C) 2009 by Retroshare Team     <retroshare.project@gmail.com>    *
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

#include <QTextDocument>
#include <QPainter>
#include <QAbstractTextDocumentLayout>
#include <QAbstractItemView>

#include "IMHistoryItemPainter.h"

/* The text is laid out to the width of the view, the same for the size of the row and to paint it */
static int textWidth(const QStyleOptionViewItem &option)
{
    const QAbstractItemView *view = qobject_cast<const QAbstractItemView*>(option.widget);
    return view ? view->viewport()->width() : option.rect.width();
}

IMHistoryItemPainter::IMHistoryItemPainter(const QString &text)
{
    itemText = text;
}

QSize IMHistoryItemPainter::sizeHint(const QStyleOptionViewItem &option) const
{
    QTextDocument doc;
    doc.setHtml(itemText);
    doc.setTextWidth(textWidth(option));
    return doc.size().toSize();
}

void IMHistoryItemPainter::paint(QPainter *painter, const QStyleOptionViewItem &option, EditMode /*mode*/) const
{
//    if (mode == Editable) {
//        painter->setBrush(option.palette.highlight());
//    } else {
        painter->setBrush(option.palette.windowText());
//    }
    if (option.state & QStyle::State_Selected) {
        painter->fillRect(option.rect, option.palette.highlight());
    }

    painter->save();

    QTextDocument doc;
    doc.setHtml(itemText);
    QAbstractTextDocumentLayout::PaintContext context;
    doc.setTextWidth(textWidth(option));
    painter->translate(option.rect.x(), option.rect.y());
    doc.documentLayout()->draw(painter, context);

    painter->restore();
}
