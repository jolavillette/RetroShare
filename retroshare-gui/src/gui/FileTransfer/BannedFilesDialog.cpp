/*******************************************************************************
 * retroshare-gui/src/gui/FileTransfer/BannedFilesDialog.cpp                   *
 *                                                                             *
 * Copyright 2018 by Retroshare Team <retroshare.project@gmail.com>            *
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

#include <QMenu>
#include <QDateTime>

#include "retroshare/rsfiles.h"

#include "BannedFilesDialog.h"
#include "util/DateTime.h"

#define COLUMN_FILE_NAME 0
#define COLUMN_FILE_HASH 1
#define COLUMN_FILE_SIZE 2
#define COLUMN_FILE_TIME 3

namespace
{
/* Table item sorted by a number, whatever the text it shows */
class NumberSortedItem : public QTableWidgetItem
{
public:
	NumberSortedItem(const QString& text, qulonglong number) : QTableWidgetItem(text)
	{
		setData(Qt::UserRole, number);
	}

	bool operator<(const QTableWidgetItem& other) const override
	{
		return data(Qt::UserRole).toULongLong() < other.data(Qt::UserRole).toULongLong();
	}
};
}

BannedFilesDialog::BannedFilesDialog(QWidget *parent)
    : QDialog(parent, Qt::WindowTitleHint | Qt::WindowMinMaxButtonsHint | Qt::WindowCloseButtonHint)
{
    ui.setupUi(this);

    fillFilesList() ;

	connect(ui.bannedFiles_TW, SIGNAL(customContextMenuRequested(QPoint)), this, SLOT(bannedFilesContextMenu(QPoint)));
}

BannedFilesDialog::~BannedFilesDialog() {}

void BannedFilesDialog::unbanFiles()
{
	const QModelIndexList rows = ui.bannedFiles_TW->selectionModel()->selectedRows(COLUMN_FILE_HASH);

	if(rows.isEmpty())
		return;

	for(const QModelIndex& index : rows)
		rsFiles->unbanFile(RsFileHash(index.data(Qt::UserRole).toString().toStdString()));

	fillFilesList();
}

void BannedFilesDialog::bannedFilesContextMenu(QPoint)
{
	QMenu menu(this);

	QAction *action = menu.addAction(QIcon(":/images/FeedAdd.png"), tr("Remove"), this, SLOT(unbanFiles()));
	action->setEnabled(ui.bannedFiles_TW->selectionModel()->hasSelection());

	menu.exec(QCursor::pos());
}

void BannedFilesDialog::fillFilesList()
{
    std::map<RsFileHash,BannedFileEntry> banned_files ;

    rsFiles->getPrimaryBannedFilesList(banned_files);
    int row=0;

    /* A sorted table moves a row as soon as its cell of the sort column is set, which would put the
     * next cells of the file in another row. */
    ui.bannedFiles_TW->setSortingEnabled(false);
    ui.bannedFiles_TW->clearSelection();
    ui.bannedFiles_TW->setRowCount(banned_files.size()) ;

    for(auto it(banned_files.begin());it!=banned_files.end();++it)
    {
		ui.bannedFiles_TW->setItem(row, COLUMN_FILE_NAME, new QTableWidgetItem(QIcon(),QString::fromUtf8(it->second.mFilename.c_str()),0));
		ui.bannedFiles_TW->setItem(row, COLUMN_FILE_HASH, new QTableWidgetItem(QIcon(),QString::fromStdString(it->first.toStdString()),0));
		ui.bannedFiles_TW->setItem(row, COLUMN_FILE_SIZE, new NumberSortedItem(QString::number(it->second.mSize), it->second.mSize));
		ui.bannedFiles_TW->setItem(row, COLUMN_FILE_TIME, new NumberSortedItem(DateTime::DateTimeFromTime_t(it->second.mBanTimeStamp).toString(), it->second.mBanTimeStamp));

		ui.bannedFiles_TW->item(row, COLUMN_FILE_HASH)->setData(Qt::UserRole, QString::fromStdString(it->first.toStdString()));

		row++;
    }

    ui.bannedFiles_TW->setSortingEnabled(true);
}
