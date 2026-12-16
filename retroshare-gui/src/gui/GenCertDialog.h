/*******************************************************************************
 * gui/GenCertDialog.h                                                         *
 *                                                                             *
 * Copyright (C) 2006 Crypton         <retroshare.project@gmail.com>           *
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

#ifndef _GENCERTDIALOG_H
#define _GENCERTDIALOG_H

#include "ui_GenCertDialog.h"

#include <functional>

class QMouseEvent ;

class GenCertDialog : public QDialog
{
	Q_OBJECT

public:
	/** Default constructor */
	explicit GenCertDialog(bool onlyGenerateIdentity, QWidget *parent = 0);

	virtual ~GenCertDialog() ;
	virtual void mouseMoveEvent(QMouseEvent *e) ;
	QString getGXSNickname() {return mGXSNickname;}

	/** Ignored while the profile is being made. */
	void reject() override;

private slots:
	void genPerson();
	bool importIdentity();
	void exportIdentity();
	void setupState();
    void switchReuseExistingNode();
	void grabMouse();
	void updateCheckLabels();
	void useI2pChecked(bool checked);

private:
	void initKeyList();

	/** Hides the fields and buttons once the profile is being made. */
	void hideInputs();
	/** Shows @p text with a busy bar in place of the fields. */
	void showProgress(const QString& text);
	/** Runs @p work on a thread of its own while the dialog shows @p text and
	 *  keeps repainting: making keys takes seconds, and a window that does
	 *  not answer looks like a crash. */
	void runWithProgress(const QString& text, const std::function<void()>& work);

	/** Qt Designer generated object */
	Ui::GenCertDialog ui;

	bool genNewGPGKey;
	bool haveGPGKeys;
	bool mOnlyGenerateIdentity;
    bool mAllFieldsOk ;
    bool mEntropyOk ;
	QAction *mHiddenAddrCheck ;
	QString mGXSNickname;

	QTimer *entropy_timer ;
	bool mCreating = false;
};

#endif
