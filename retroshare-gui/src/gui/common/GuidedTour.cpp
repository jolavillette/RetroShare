/*******************************************************************************
 * gui/common/GuidedTour.cpp                                                   *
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

#include "GuidedTour.h"

#include <QEvent>
#include <QFrame>
#include <QHBoxLayout>
#include <QKeyEvent>
#include <QLabel>
#include <QLineEdit>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QPushButton>
#include <QScrollArea>
#include <QVBoxLayout>
#include <QWheelEvent>

#include "util/rsdebug.h"

static const int CHECK_INTERVAL_MS = 250;
static const int RING_MARGIN = 4;	// between the widget of the step and its ring
static const int RING_WIDTH = 3;
static const int BUBBLE_GAP = 12;	// between the ring and the bubble
static const int WINDOW_MARGIN = 8;
static const int BUBBLE_WIDTH_CHARS = 56;

/* ------------------------------------------------------------------------- */

GuidedTourOverlay::GuidedTourOverlay(QWidget *window)
    : QWidget(window), mDim(true)
{
	setObjectName("GuidedTourOverlay");
	setFocusPolicy(Qt::NoFocus);
}

QRect GuidedTourOverlay::ringRect() const
{
	return mHole.adjusted(-RING_MARGIN, -RING_MARGIN, RING_MARGIN, RING_MARGIN);
}

void GuidedTourOverlay::setState(const QRect& hole, bool dim, const QRect& bubble)
{
	if(hole == mHole && dim == mDim && bubble == mBubble)
		return;

	mHole = hole;
	mDim = dim;
	mBubble = bubble;

	/* What the overlay covers, and so keeps the clicks of: all the window when
	 * it greys it out, else the ring alone; never the widget of the step. */
	QRegion region;
	if(mDim)
		region = QRegion(rect());
	else if(!mHole.isNull())
		region = QRegion(ringRect().adjusted(-RING_WIDTH, -RING_WIDTH, RING_WIDTH, RING_WIDTH));

	if(!mHole.isNull())
		region -= QRegion(mHole);

	region += QRegion(mBubble);
	setMask(region);
	update();
}

void GuidedTourOverlay::paintEvent(QPaintEvent *)
{
	QPainter painter(this);
	painter.setRenderHint(QPainter::Antialiasing);

	QPainterPath ring;
	if(!mHole.isNull())
		ring.addRoundedRect(QRectF(ringRect()), 6, 6);

	if(mDim)
	{
		QPainterPath all;
		all.addRect(QRectF(rect()));
		painter.fillPath(all.subtracted(ring), QColor(0, 0, 0, 110));
	}

	if(!mHole.isNull())
	{
		painter.setPen(QPen(palette().color(QPalette::Highlight), RING_WIDTH));
		painter.setBrush(Qt::NoBrush);
		painter.drawPath(ring);
	}
}

/* The greyed out part of the window takes no click. */
void GuidedTourOverlay::mousePressEvent(QMouseEvent *event) { event->accept(); }
void GuidedTourOverlay::mouseReleaseEvent(QMouseEvent *event) { event->accept(); }
void GuidedTourOverlay::mouseDoubleClickEvent(QMouseEvent *event) { event->accept(); }
void GuidedTourOverlay::wheelEvent(QWheelEvent *event) { event->accept(); }

/* ------------------------------------------------------------------------- */

GuidedTour::GuidedTour(QWidget *window, int firstNumber, int total)
    : QObject(window), mWindow(window), mIndex(0), mFirstNumber(firstNumber), mTotal(total),
      mTargetShown(false), mWasDone(false), mFinished(false)
{
	/* The bubble has colours of its own, like a tool tip: a theme may give
	 * widgets no background at all (the ":default" style sheet), and its text
	 * colour may be meant for another background. Set on the overlay, these
	 * rules win over those of the application. */
	mOverlay = new GuidedTourOverlay(window);
	mOverlay->setStyleSheet(
	        "QWidget#GuidedTourOverlay { background: transparent; }"
	        "QFrame#GuidedTourBubble { background-color: #FFFFFF; border: 2px solid #3DAEE9; border-radius: 8px; }"
	        "QFrame#GuidedTourBubble QLabel { border: none; background: transparent; color: #19232D; }"
	        "QFrame#GuidedTourBubble QLabel#GuidedTourCounter { color: #5C6B77; }");
	mOverlay->hide();

	mBubble = new QFrame(mOverlay);
	mBubble->setObjectName("GuidedTourBubble");

	mCounterLabel = new QLabel(mBubble);
	mCounterLabel->setObjectName("GuidedTourCounter");
	mTitleLabel = new QLabel(mBubble);
	QFont titleFont = mTitleLabel->font();
	titleFont.setBold(true);
	titleFont.setPointSizeF(titleFont.pointSizeF() * 1.2);
	mTitleLabel->setFont(titleFont);
	mTitleLabel->setWordWrap(true);

	mTextLabel = new QLabel(mBubble);
	mTextLabel->setWordWrap(true);
	mTextLabel->setTextFormat(Qt::PlainText);

	mNoteLabel = new QLabel(mBubble);
	mNoteLabel->setWordWrap(true);
	mNoteLabel->setTextFormat(Qt::PlainText);
	QFont noteFont = mNoteLabel->font();
	noteFont.setItalic(true);
	mNoteLabel->setFont(noteFont);
	mNoteLabel->hide();

	mCloseButton = new QPushButton(tr("Close"), mBubble);
	mRestartButton = new QPushButton(tr("Restart"), mBubble);
	mPreviousButton = new QPushButton(tr("Previous"), mBubble);
	mNextButton = new QPushButton(tr("Next"), mBubble);

	/* A click on a button leaves the focus in the field of the step. */
	for(QPushButton *button : { mCloseButton, mRestartButton, mPreviousButton, mNextButton })
	{
		button->setFocusPolicy(Qt::TabFocus);
		button->setAutoDefault(false);
	}

	mButtons = new QHBoxLayout;
	mButtons->addWidget(mCloseButton);
	mButtons->addWidget(mRestartButton);
	mButtons->addStretch();
	mButtons->addWidget(mPreviousButton);
	mButtons->addWidget(mNextButton);

	QVBoxLayout *layout = new QVBoxLayout(mBubble);
	layout->setContentsMargins(14, 10, 14, 10);
	layout->addWidget(mCounterLabel);
	layout->addWidget(mTitleLabel);
	layout->addWidget(mTextLabel);
	layout->addWidget(mNoteLabel);
	layout->addSpacing(4);
	layout->addLayout(mButtons);

	connect(mCloseButton, &QPushButton::clicked, this, &GuidedTour::close);
	connect(mRestartButton, &QPushButton::clicked, this, &GuidedTour::restart);
	connect(mPreviousButton, &QPushButton::clicked, this, &GuidedTour::previous);
	connect(mNextButton, &QPushButton::clicked, this, &GuidedTour::next);

	mTimer.setInterval(CHECK_INTERVAL_MS);
	connect(&mTimer, &QTimer::timeout, this, &GuidedTour::check);

	window->installEventFilter(this);
}

GuidedTour::~GuidedTour()
{
	delete mOverlay;	// already gone when the window is
}

void GuidedTour::addStep(const Step& step)
{
	mSteps.push_back(step);
}

void GuidedTour::start()
{
	if(mSteps.empty() || !mWindow)
		return;

	mOverlay->setGeometry(mWindow->rect());
	mOverlay->show();
	mOverlay->raise();
	mTimer.start();
	showStep(0, true);
}

void GuidedTour::showStep(int index, bool forward, const QString& error)
{
	if(mFinished || index < 0 || index >= int(mSteps.size()))
		return;

	/* Going forward, the waits that are already over are passed. */
	while(forward && index + 1 < int(mSteps.size()) && mSteps[index].skipWhenDone
	      && mSteps[index].done && mSteps[index].done())
		++index;

	if(mTarget)
		mTarget->removeEventFilter(this);
	mTarget = nullptr;
	mTargetShown = false;

	mIndex = index;
	mError = error;
	const Step& step = mSteps[mIndex];
	mWasDone = !step.done || step.done();
	mStepTime.start();

	RsInfo() << "Guided tour: step " << mFirstNumber + mIndex << " \"" << step.title.toStdString() << "\""
	         << (error.isEmpty() ? std::string() : " after a failure: " + error.toStdString());

	if(step.enter)
		step.enter();

	updateTexts();
	check();
}

void GuidedTour::updateTexts()
{
	const Step& step = mSteps[mIndex];
	const int count = int(mSteps.size());
	const int total = mTotal > 0 ? mTotal : mFirstNumber + count - 1;

	mCounterLabel->setText(tr("Step %1 of %2").arg(mFirstNumber + mIndex).arg(total));
	mTitleLabel->setText(step.title);
	mTextLabel->setText(step.text);
	mNoteLabel->setStyleSheet(mError.isEmpty() ? QString() : QString("color: #c0392b;"));

	mPreviousButton->setEnabled(mIndex > 0);
	mRestartButton->setEnabled(mIndex > 0);
	mNextButton->setText(mIndex + 1 == count ? tr("Finish") : tr("Next"));
	mNextButton->setVisible(!step.hideNext);
}

void GuidedTour::check()
{
	if(mFinished || !mWindow)
		return;

	/* The window may be hidden for a while: the profile dialog while the
	 * profile is made. */
	if(!mWindow->isVisible())
		return;

	const Step& step = mSteps[mIndex];

	if(step.failure && mIndex > 0)
	{
		const QString error = step.failure();
		if(!error.isEmpty())
		{
			showStep(mIndex - 1, false, error);
			return;
		}
	}

	const bool done = !step.done || step.done();
	if(done && !mWasDone && step.autoAdvance && mIndex + 1 < int(mSteps.size()))
	{
		next();
		return;
	}
	mWasDone = done;
	mNextButton->setEnabled(done);

	QString note = mError;
	if(note.isEmpty() && step.note)
		note = step.note(int(mStepTime.elapsed() / 1000));
	if(note != mNoteLabel->text())
		mNoteLabel->setText(note);
	mNoteLabel->setVisible(!note.isEmpty());

	QWidget *target = currentTarget();
	const QRect hole = target ? targetRect(target) : QRect();

	if(mOverlay->geometry() != mWindow->rect())
		mOverlay->setGeometry(mWindow->rect());

	placeBubble(hole);
	mOverlay->setState(hole, step.dim, mBubble->geometry());

	/* Above the widgets the window made after it, raised only then: raising
	 * repaints the whole window. */
	const QObjectList& children = mWindow->children();
	for(auto it = children.crbegin(); it != children.crend(); ++it)
		if((*it)->isWidgetType())
		{
			if(*it != mOverlay.data())
				mOverlay->raise();
			break;
		}
}

QWidget *GuidedTour::currentTarget()
{
	const Step& step = mSteps[mIndex];
	QWidget *target = mTarget;

	if(!target || !target->isVisible())
	{
		target = nullptr;

		if(step.findTarget)
			target = step.findTarget();
		else if(!step.target.isEmpty())
			for(QWidget *widget : mWindow->findChildren<QWidget*>(step.target))
				if(widget->isVisible())
				{
					target = widget;
					break;
				}

		if(target && (target == mWindow || !mWindow->isAncestorOf(target) || !target->isVisible()))
			target = nullptr;

		if(target != mTarget)
		{
			if(mTarget)
				mTarget->removeEventFilter(this);

			mTarget = target;
			mTargetShown = false;

			if(qobject_cast<QLineEdit*>(target))
				target->installEventFilter(this);
		}
	}

	if(target && !mTargetShown)
	{
		mTargetShown = true;

		for(QWidget *parent = target->parentWidget(); parent && parent != mWindow; parent = parent->parentWidget())
			if(QScrollArea *area = qobject_cast<QScrollArea*>(parent))
			{
				area->ensureWidgetVisible(target, 20, 20);
				break;
			}

		if(qobject_cast<QLineEdit*>(target))
			target->setFocus(Qt::OtherFocusReason);
	}

	return target;
}

QRect GuidedTour::targetRect(QWidget *target) const
{
	/* The part of the widget in sight: its parents clip it (scroll areas). */
	QRect rect(target->mapTo(mWindow, QPoint(0, 0)), target->size());

	for(QWidget *parent = target->parentWidget(); parent && parent != mWindow; parent = parent->parentWidget())
		rect &= QRect(parent->mapTo(mWindow, QPoint(0, 0)), parent->size());

	return rect.isEmpty() ? QRect() : rect;
}

void GuidedTour::placeBubble(const QRect& hole)
{
	const QRect area = mWindow->rect().adjusted(WINDOW_MARGIN, WINDOW_MARGIN, -WINDOW_MARGIN, -WINDOW_MARGIN);

	/* Wide enough for the buttons, whose texts are longer in some languages. */
	const QMargins margins = mBubble->layout()->contentsMargins() + mBubble->contentsMargins();
	const int width = qMin(area.width(), qMax(mBubble->fontMetrics().averageCharWidth() * BUBBLE_WIDTH_CHARS,
	                                          mButtons->sizeHint().width() + margins.left() + margins.right()));
	int height = mBubble->layout()->hasHeightForWidth() ? mBubble->layout()->totalHeightForWidth(width)
	                                                    : mBubble->layout()->totalSizeHint().height();
	height = qMin(qMax(height, mBubble->layout()->totalMinimumSize().height()), area.height());

	const QSize size(width, height);
	auto clamped = [&area, &size](QPoint pos)
	{
		pos.setX(qBound(area.left(), pos.x(), area.right() - size.width() + 1));
		pos.setY(qBound(area.top(), pos.y(), area.bottom() - size.height() + 1));
		return QRect(pos, size);
	};

	QRect bubble;

	if(hole.isNull())
	{
		/* Nothing to point at: in the middle of a greyed out window, else in
		 * a corner, out of the way. */
		if(mSteps[mIndex].dim)
			bubble = clamped(area.center() - QPoint(width / 2, height / 2));
		else
			bubble = clamped(QPoint(area.right() - width + 1, area.bottom() - height + 1));
	}
	else
	{
		/* Below the widget, else above, right or left, without covering it. */
		const QRect ring = hole.adjusted(-RING_MARGIN - RING_WIDTH, -RING_MARGIN - RING_WIDTH,
		                                 RING_MARGIN + RING_WIDTH, RING_MARGIN + RING_WIDTH);
		const QPoint candidates[] = {
		    QPoint(ring.center().x() - width / 2, ring.bottom() + BUBBLE_GAP),
		    QPoint(ring.center().x() - width / 2, ring.top() - BUBBLE_GAP - height),
		    QPoint(ring.right() + BUBBLE_GAP, ring.center().y() - height / 2),
		    QPoint(ring.left() - BUBBLE_GAP - width, ring.center().y() - height / 2)
		};

		for(const QPoint& pos : candidates)
		{
			const QRect rect = clamped(pos);
			if(!rect.intersects(ring))
			{
				bubble = rect;
				break;
			}
		}

		/* No room around it: at the far side of the window. */
		if(bubble.isNull())
			bubble = clamped(QPoint(area.center().x() - width / 2,
			                        hole.center().y() < area.center().y() ? area.bottom() : area.top()));
	}

	if(mBubble->geometry() != bubble)
		mBubble->setGeometry(bubble);
}

bool GuidedTour::eventFilter(QObject *watched, QEvent *event)
{
	if(watched == mWindow)
	{
		if(event->type() == QEvent::Resize || event->type() == QEvent::Show)
			QTimer::singleShot(0, this, &GuidedTour::check);

		return false;
	}

	/* Enter in the field of a step: Next, and not the default button of the
	 * window, which may be the one that ends it. */
	if(watched == mTarget && event->type() == QEvent::KeyPress)
	{
		const int key = static_cast<QKeyEvent*>(event)->key();
		if(key == Qt::Key_Return || key == Qt::Key_Enter)
		{
			/* The step itself and not the Next button, which only follows
			 * at the next check: Enter often comes right after the typing. */
			const Step& step = mSteps[mIndex];
			if(!step.hideNext && (!step.done || step.done()))
				QTimer::singleShot(0, this, &GuidedTour::next);
			return true;
		}
	}

	return QObject::eventFilter(watched, event);
}

void GuidedTour::next()
{
	if(mFinished)
		return;

	if(mIndex + 1 >= int(mSteps.size()))
	{
		finish(true);
		return;
	}

	showStep(mIndex + 1, true);
}

void GuidedTour::previous()
{
	if(mIndex > 0)
		showStep(mIndex - 1, false);
}

void GuidedTour::restart()
{
	showStep(0, false);
}

void GuidedTour::close()
{
	finish(false);
}

void GuidedTour::finish(bool completed)
{
	if(mFinished)
		return;

	mFinished = true;
	mTimer.stop();

	if(mTarget)
		mTarget->removeEventFilter(this);
	if(mWindow)
		mWindow->removeEventFilter(this);

	RsInfo() << "Guided tour: " << (completed ? "finished" : "closed") << " at step " << mFirstNumber + mIndex;

	/* Later: this may run in a click on one of its buttons. */
	if(mOverlay)
	{
		mOverlay->hide();
		mOverlay->deleteLater();
	}

	emit finished(completed);
	deleteLater();
}
