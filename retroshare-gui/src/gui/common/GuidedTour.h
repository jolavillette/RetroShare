/*******************************************************************************
 * gui/common/GuidedTour.h                                                     *
 *                                                                             *
 * Copyright (c) 2026 Retroshare Team <retroshare.project@gmail.com>           *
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

#ifndef GUIDEDTOUR_H
#define GUIDEDTOUR_H

#include <QElapsedTimer>
#include <QObject>
#include <QPointer>
#include <QTimer>
#include <QWidget>

#include <functional>
#include <vector>

class QFrame;
class QHBoxLayout;
class QLabel;
class QPushButton;

/** Covers the window of a GuidedTour: greys it out around the widget of the
 *  step, draws a ring around that widget and holds the bubble. Its mask lets
 *  the clicks through to that widget, and everywhere when the step does not
 *  grey out the window. */
class GuidedTourOverlay : public QWidget
{
public:
	explicit GuidedTourOverlay(QWidget *window);

	void setState(const QRect& hole, bool dim, const QRect& bubble);

protected:
	void paintEvent(QPaintEvent *event) override;
	void mousePressEvent(QMouseEvent *event) override;
	void mouseReleaseEvent(QMouseEvent *event) override;
	void mouseDoubleClickEvent(QMouseEvent *event) override;
	void wheelEvent(QWheelEvent *event) override;

private:
	QRect ringRect() const;

	QRect mHole;
	QRect mBubble;
	bool mDim;
};

/**
 * A step by step guide drawn over a window of the application: each step points
 * at one widget of the window (a field to fill, a button to click) and shows a
 * bubble that says what to do, with Previous, Next, Restart and Close.
 *
 * The rest of the window can be greyed out, and then does not take mouse
 * clicks: only the widget of the step and the bubble do. A step can wait for a
 * condition (a field filled, a friend connected) and go on by itself once it
 * holds. Widgets are looked up again at every check, so a step may point at a
 * widget that only appears later (another page, a new tab).
 */
class GuidedTour : public QObject
{
	Q_OBJECT

public:
	struct Step
	{
		QString title;
		QString text;

		/** Object name of the widget to point at: the first visible widget of
		 *  the window with this name. Empty: the bubble alone. */
		QString target;
		/** Used instead of the object name when set. */
		std::function<QWidget*()> findTarget;

		/** Grey out the rest of the window and keep its clicks. A step that may
		 *  last (a wait) leaves the window usable. */
		bool dim = true;

		/** Run each time the step is shown (show a page, open a tab...). */
		std::function<void()> enter;

		/** What the step waits for; Next is enabled once it holds. Not set:
		 *  the step only explains, and Next is always enabled. */
		std::function<bool()> done;
		/** Go to the next step by itself as soon as done() turns true. */
		bool autoAdvance = false;
		/** Pass over the step, going forward, when done() already holds. */
		bool skipWhenDone = false;
		/** No Next button: the action on the widget of the step leads on
		 *  (e.g. a button that closes the window). */
		bool hideNext = false;

		/** A line under the text, read again at every check (progress, hints);
		 *  gets the seconds spent on the step. */
		std::function<QString(int seconds)> note;
		/** Not empty: the action of the previous step failed; the guide goes
		 *  back to it and shows this text. */
		std::function<QString()> failure;
	};

	/** @p firstNumber and @p total number the steps when one guide follows
	 *  another one, in another window. The guide belongs to @p window and
	 *  ends with it. */
	GuidedTour(QWidget *window, int firstNumber = 1, int total = 0);
	~GuidedTour() override;

	void addStep(const Step& step);
	void start();

	QWidget *window() const { return mWindow; }

signals:
	/** @p completed: the last step was finished; false: the user closed it. */
	void finished(bool completed);

protected:
	bool eventFilter(QObject *watched, QEvent *event) override;

private slots:
	void check();
	void next();
	void previous();
	void restart();
	void close();

private:
	void showStep(int index, bool forward, const QString& error = QString());
	void finish(bool completed);
	QWidget *currentTarget();
	QRect targetRect(QWidget *target) const;
	void placeBubble(const QRect& hole);
	void updateTexts();

	QPointer<QWidget> mWindow;
	std::vector<Step> mSteps;
	int mIndex;
	int mFirstNumber;
	int mTotal;

	QPointer<GuidedTourOverlay> mOverlay;
	QFrame *mBubble;
	QLabel *mCounterLabel;
	QLabel *mTitleLabel;
	QLabel *mTextLabel;
	QLabel *mNoteLabel;
	QPushButton *mPreviousButton;
	QPushButton *mNextButton;
	QPushButton *mRestartButton;
	QPushButton *mCloseButton;
	QHBoxLayout *mButtons;

	QTimer mTimer;
	QElapsedTimer mStepTime;
	QPointer<QWidget> mTarget;
	bool mTargetShown;	// the target was scrolled into view for this step
	bool mWasDone;
	QString mError;
	bool mFinished;
};

#endif // GUIDEDTOUR_H
