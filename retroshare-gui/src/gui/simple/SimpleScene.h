/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleScene.h                                 *
 *                                                                             *
 * Copyright (C) 2026 RetroShare Team <contact@retroshare.cc>                  *
 *                                                                             *
 * This program is free software: you can redistribute it and/or modify       *
 * it under the terms of the GNU Affero General Public License as              *
 * published by the Free Software Foundation, either version 3 of the          *
 * License, or (at your option) any later version.                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful,            *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of              *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the                *
 * GNU Affero General Public License for more details.                         *
 *                                                                             *
 * You should have received a copy of the GNU Affero General Public License    *
 * along with this program. If not, see <https://www.gnu.org/licenses/>.       *
 *                                                                             *
 *******************************************************************************/
#pragma once
#pragma once

#include <QElapsedTimer>
#include <QFont>
#include <QPainter>
#include <QPainterPath>
#include <QTimerEvent>
#include <QWidget>

#include <algorithm>
#include <cmath>
#include <vector>

/**
 * The picture above the steps of a start, drawn here without any image: the user in a circle, the layers of Tor
 * around, the friends that are found, the links to them, then the channels that come through them and fill up.
 * It only shows what SimpleSteps tells it: nothing appears that has not happened.
 */
class SimpleScene: public QWidget
{
public:
	enum Part { PROFILE, TOR, FRIENDS, LINKS, CHANNELS, FOLLOW, POSTS, PARTS };	///< the order of SimpleSteps::Step

	/// search: friends are looked for (first start). Without it the same step only opens the profile.
	explicit SimpleScene(bool search, QWidget *parent = nullptr): QWidget(parent), mSearch(search)
	{
		setFixedHeight(search? 200 : 150);
		setAttribute(Qt::WA_TransparentForMouseEvents);
	}

	void setName(const QString& name)
	{
		const QString n = name.trimmed();
		mInitial = n.left(!n.isEmpty() && n.at(0).isHighSurrogate()? 2 : 1).toUpper();
		update();
	}

	/// progress: 0 to 1, how much of the step is done. at_once: it was done before this picture was shown.
	void setPart(Part p, bool running, bool done, double progress, bool at_once = false)
	{
		if(done && !mDone[p])
			mDoneAt[p] = at_once? mNow - 10 : mNow;
		mRunning[p] = running;
		mDone[p] = done;
		mFar[p] = done? 1 : progress;
		if(at_once)
			mShown[p] = mFar[p];
	}

	/// How many friends, links, channels or posts there are.
	void setCount(Part p, int count)
	{
		std::vector<double>& births = mBirths[p];
		const size_t most = p == FRIENDS || p == LINKS? MAX_FRIENDS : TILES;
		const double apart = p == FRIENDS || p == LINKS? 0.25 : 0.1;	// one after the other, seconds
		const size_t n = std::min(most, size_t(std::max(0, count)));
		if(births.size() > n)
			births.resize(n);
		while(births.size() < n)
			births.push_back(births.empty()? mNow : std::max(mNow, births.back() + apart));
	}

	/// The time of the picture goes on by dt seconds.
	void advance(double dt)
	{
		mNow += dt;
		for(int i = 0; i < PARTS; ++i)
			mShown[i] += (mFar[i] - mShown[i]) * std::min(1.0, 5 * dt);
		const double side = mRunning[CHANNELS] || mDone[CHANNELS]? 1 : 0;
		mSide += (side - mSide) * std::min(1.0, 3 * dt);
	}

protected:
	void showEvent(QShowEvent *) override
	{
		mClock.start();
		if(!mTimer)
			mTimer = startTimer(33);
	}
	void hideEvent(QHideEvent *) override
	{
		if(mTimer)
			killTimer(mTimer);
		mTimer = 0;
	}
	void timerEvent(QTimerEvent *e) override
	{
		if(e->timerId() != mTimer)
			return QWidget::timerEvent(e);
		advance(std::min(0.1, mClock.restart() / 1000.0));	// after a busy moment it goes on, it does not jump
		update();
	}

	void paintEvent(QPaintEvent *) override
	{
		QPainter p(this);
		p.setRenderHint(QPainter::Antialiasing);
		const QPointF me(width() * (0.5 - 0.215 * mSide), height() / 2.0);

		paintSearch(p, me);
		paintLinks(p, me);
		paintTor(p, me);
		paintFriends(p, me);
		paintTiles(p, me, true);
		paintMe(p, me);
		paintTiles(p, me, false);
	}

private:
	static const int MAX_FRIENDS = 8;
	static const int COLUMNS = 4;
	static const int TILES = 12;

	static QColor orange(double a = 1) { return color(0xFF, 0x9F, 0x43, a); }
	static QColor green(double a = 1) { return color(0x3D, 0xDC, 0x84, a); }
	static QColor violet(double a = 1) { return color(0xA0, 0x82, 0xF0, a); }
	static QColor grey(double a = 1) { return color(0x5B, 0x66, 0x7A, a); }
	static QColor color(int r, int g, int b, double a) { return QColor(r, g, b, int(255 * within(a))); }
	static double within(double v) { return std::max(0.0, std::min(1.0, v)); }
	static double smooth(double v) { v = within(v); return v * v * (3 - 2 * v); }
	/// Grows from 0 to 1 and a little over before it settles.
	static double pop(double v) { v = within(v) - 1; return 1 + 2.7 * v * v * v + 1.7 * v * v; }
	static QPointF between(const QPointF& a, const QPointF& b, double v) { return a + (b - a) * v; }

	double age(Part p, size_t i) const { return i < mBirths[p].size()? mNow - mBirths[p][i] : -1; }

	QPointF friendAt(const QPointF& me, size_t i) const
	{
		// On both sides, clear of the layers of Tor; a friend that comes does not move the others.
		static const double DEGREES[MAX_FRIENDS] = { -25, 155, 25, 205, -62, 118, 62, 242 };
		const double a = DEGREES[i % MAX_FRIENDS] * M_PI / 180 + 0.05 * std::sin(mNow * 0.7 + i * 1.9);
		return me + QPointF(142 * std::cos(a), (height() / 2.0 - 24) * std::sin(a));
	}

	QRectF tileAt(size_t i) const
	{
		const double w = 46, h = 40, gap = 9;
		const double left = width() - COLUMNS * w - (COLUMNS - 1) * gap - 8;
		const double top = (height() - 3 * h - 2 * gap) / 2;
		return QRectF(left + (i % COLUMNS) * (w + gap), top + (i / COLUMNS) * (h + gap), w, h);
	}

	// Waves that go out from the user while friends are looked for.
	void paintSearch(QPainter& p, const QPointF& me)
	{
		if(!mSearch || !mRunning[FRIENDS])
			return;
		p.setBrush(Qt::NoBrush);
		for(int i = 0; i < 3; ++i)
		{
			const double v = std::fmod(mNow * 0.4 + i / 3.0, 1.0);
			p.setPen(QPen(orange(0.45 * (1 - v)), 2));
			p.drawEllipse(me, 60 + 130 * v, 60 + (height() / 2.0 - 62) * v);
		}
	}

	void paintLinks(QPainter& p, const QPointF& me)
	{
		for(size_t i = 0; i < mBirths[FRIENDS].size(); ++i)
		{
			const QPointF f = friendAt(me, i);
			const double up = smooth(age(LINKS, i) / 0.6);
			if(age(FRIENDS, i) < 0.3)
				continue;
			if(mRunning[LINKS] && up < 1)
			{
				QPen pen(grey(0.8), 1.5, Qt::CustomDashLine);
				pen.setDashPattern({ 3, 4 });
				pen.setDashOffset(-mNow * 9);
				p.setPen(pen);
				p.drawLine(me, f);
			}
			if(up <= 0)
				continue;
			p.setPen(QPen(green(0.6), 2));
			p.drawLine(f, between(f, me, up));
			if(up < 1)
				continue;
			// Something comes through it.
			const double v = std::fmod(mNow * 0.55 + i * 0.37, 1.0);
			p.setPen(Qt::NoPen);
			p.setBrush(green(std::sin(M_PI * v)));
			p.drawEllipse(between(f, me, v), 3, 3);
		}
	}

	// Three layers, as an onion: they close one after the other, then turn slowly.
	void paintTor(QPainter& p, const QPointF& me)
	{
		if(!mRunning[TOR] && !mDone[TOR])
			return;
		const double calm = mDone[TOR]? smooth((mNow - mDoneAt[TOR]) / 0.8) : 0;
		p.setPen(Qt::NoPen);
		p.setBrush(color(0x0E, 0x10, 0x14, 0.9));	// the links stop at the outer layer
		p.drawEllipse(me, 63, 63);
		p.setBrush(violet(0.10 * mShown[TOR]));
		p.drawEllipse(me, 63, 63);
		p.setBrush(Qt::NoBrush);
		for(int i = 0; i < 3; ++i)
		{
			const double r = 43 + 10 * i;
			const double shut = within(mShown[TOR] * 3 - i);
			const double turn = mNow * (i % 2? -1 : 1) * (40 - 9 * i) * (1 - 0.75 * calm);
			const QRectF box(me.x() - r, me.y() - r, 2 * r, 2 * r);
			p.setPen(QPen(violet(0.18), 3));
			p.drawEllipse(box);
			// While it closes, a short piece turns: something happens even when Tor says nothing for a while.
			const double span = 50 + (300 - 50) * shut;
			p.setPen(QPen(violet(0.35 + 0.55 * std::max(shut, calm)), 3, Qt::SolidLine, Qt::RoundCap));
			p.drawArc(box, int(16 * turn), int(16 * span));
		}
		const double flash = mDone[TOR]? mNow - mDoneAt[TOR] : 9;
		if(flash < 0.8)
		{
			p.setPen(QPen(violet(1 - flash / 0.8), 3));
			const double r = 63 + (height() / 2.0 - 66) * flash / 0.8;
			p.drawEllipse(me, r, r);
		}
	}

	// Head and shoulders.
	static void paintPerson(QPainter& p, const QPointF& c, double r, const QColor& col)
	{
		p.save();
		QPainterPath in;
		in.addEllipse(c, r, r);
		p.setClipPath(in);
		p.setPen(Qt::NoPen);
		p.setBrush(col);
		p.drawEllipse(c + QPointF(0, -0.22 * r), 0.34 * r, 0.34 * r);
		p.drawEllipse(c + QPointF(0, 0.85 * r), 0.66 * r, 0.62 * r);
		p.restore();
	}

	void paintFriends(QPainter& p, const QPointF& me)
	{
		for(size_t i = 0; i < mBirths[FRIENDS].size(); ++i)
		{
			const double a = age(FRIENDS, i);
			if(a <= 0)
				continue;
			const double r = 17 * pop(a / 0.5);
			const double up = smooth(age(LINKS, i) / 0.6);
			const QPointF f = friendAt(me, i);
			const QColor edge = up > 0.5? green() : grey();
			p.setPen(QPen(edge, 2));
			p.setBrush(QColor(0x1A, 0x1E, 0x26));
			p.drawEllipse(f, r, r);
			paintPerson(p, f, r - 1, up > 0.5? green(0.9) : color(0x8A, 0x94, 0xA6, 1));
		}
	}

	void paintMe(QPainter& p, const QPointF& me)
	{
		const double r = 30, made = mShown[PROFILE];
		const double since = mDone[PROFILE]? mNow - mDoneAt[PROFILE] : 0;
		if(mRunning[PROFILE])
		{
			// Bits that come together.
			p.setPen(Qt::NoPen);
			for(int i = 0; i < 14; ++i)
			{
				const double v = std::fmod(mNow * 0.45 + i * 0.618, 1.0);
				const double a = i * 2.4 + 2.2 * v, d = r + 70 * (1 - v) * (1 - v);
				p.setBrush(orange(0.9 * std::sin(M_PI * v)));
				p.drawEllipse(me + QPointF(d * std::cos(a), d * std::sin(a)), 1.5 + 2 * v, 1.5 + 2 * v);
			}
		}
		const double k = mDone[PROFILE] && since < 0.5? 0.85 + 0.15 * pop(since / 0.5) : mDone[PROFILE]? 1 : 0.85;
		p.setPen(QPen(QColor(0x2A, 0x30, 0x3B), 4));
		p.setBrush(QColor(0x1A, 0x1E, 0x26));
		p.drawEllipse(me, r * k, r * k);
		const QRectF box(me.x() - r * k, me.y() - r * k, 2 * r * k, 2 * r * k);
		p.setBrush(Qt::NoBrush);
		p.setPen(QPen(orange(), 4, Qt::SolidLine, Qt::RoundCap));
		p.drawArc(box, 90 * 16, -int(360 * 16 * made));
		if(mInitial.isEmpty())
			paintPerson(p, me, (r - 3) * k, orange(0.25 + 0.75 * made));
		else
		{
			QFont f = font();
			f.setPixelSize(int(30 * k));
			f.setBold(true);
			p.setFont(f);
			p.setPen(color(0xEC, 0xEE, 0xF2, 0.25 + 0.75 * made));
			p.drawText(box, Qt::AlignCenter, mInitial);
		}
	}

	// The channels: they come from a friend, through the user, to their place.
	// arriving: those between the friend and the user, which pass behind the user.
	void paintTiles(QPainter& p, const QPointF& me, bool arriving)
	{
		if(mSide < 0.02)
			return;
		const double there = smooth((mSide - 0.4) / 0.6);
		for(size_t i = 0; !arriving && i < size_t(TILES); ++i)
		{
			const QRectF place = tileAt(i);
			QPen pen(grey(0.4 * there), 1, Qt::DashLine);
			p.setPen(pen);
			p.setBrush(Qt::NoBrush);
			p.drawRoundedRect(place, 7, 7);
		}
		for(size_t i = 0; i < mBirths[CHANNELS].size(); ++i)
		{
			const double a = age(CHANNELS, i) - 0.5;	// the user has moved aside first
			if(a <= 0 || arriving != (a < 0.65))
				continue;
			const QRectF place = tileAt(i);
			QPointF at = place.center();
			double size = 1;
			const size_t links = std::max<size_t>(1, std::min(mBirths[LINKS].size(), mBirths[FRIENDS].size()));
			if(a < 0.5)
			{
				at = between(friendAt(me, i % links), me, smooth(a / 0.5));
				size = 0.3;
			}
			else if(a < 1.1)
			{
				const double v = smooth((a - 0.5) / 0.6);
				at = between(me, place.center(), v) + QPointF(0, -34 * std::sin(M_PI * v));
				size = 0.3 + 0.7 * v;
			}
			paintTile(p, at, size, i);
		}
	}

	void paintTile(QPainter& p, const QPointF& c, double size, size_t i)
	{
		const double followed = smooth(age(FOLLOW, i) / 0.35);
		const double full = age(POSTS, i) > 0? pop(age(POSTS, i) / 0.45) : 0;
		const double bump = followed > 0 && followed < 1? 1 + 0.18 * std::sin(M_PI * followed) : 1;
		p.save();
		p.translate(c);
		p.scale(size * bump, size * bump);
		const QRectF box(-23, -20, 46, 40);
		p.setPen(QPen(followed > 0.5? orange() : grey(), 2));
		p.setBrush(followed > 0.5? QColor(0x3A, 0x2A, 0x1A) : QColor(0x20, 0x26, 0x31));
		p.drawRoundedRect(box, 7, 7);
		if(full > 0)
		{
			p.scale(full, full);
			paintKind(p, int(i * 5 % 4));
		}
		else
		{
			// A channel whose content is not there yet: lines.
			p.setPen(Qt::NoPen);
			p.setBrush(followed > 0.5? orange(0.45) : grey(0.7));
			p.drawRoundedRect(QRectF(-14, -8, 28, 5), 2.5, 2.5);
			p.drawRoundedRect(QRectF(-14, 3, 18, 5), 2.5, 2.5);
		}
		p.restore();
	}

	// A film, a song, a picture, a book.
	static void paintKind(QPainter& p, int kind)
	{
		const QColor light(0xFF, 0xD9, 0xB0);
		p.setPen(Qt::NoPen);
		p.setBrush(light);
		if(kind == 0)
			p.drawPolygon(QPolygonF({ QPointF(-7, -10), QPointF(-7, 10), QPointF(11, 0) }));
		else if(kind == 1)
		{
			p.drawEllipse(QPointF(-6, 8), 4.5, 3.6);
			p.drawEllipse(QPointF(7, 5), 4.5, 3.6);
			p.setPen(QPen(light, 2.4));
			p.drawLine(QPointF(-2.6, 8), QPointF(-2.6, -8));
			p.drawLine(QPointF(10.4, 5), QPointF(10.4, -11));
			p.setPen(QPen(light, 4));
			p.drawLine(QPointF(-1.8, -7.6), QPointF(9.6, -10.2));
		}
		else if(kind == 2)
		{
			p.drawEllipse(QPointF(-7, -6), 3.4, 3.4);
			p.drawPolygon(QPolygonF({ QPointF(-14, 11), QPointF(-6, 1), QPointF(-1, 6), QPointF(5, -4), QPointF(14, 11) }));
		}
		else
		{
			p.drawPolygon(QPolygonF({ QPointF(-1, -7), QPointF(-13, -10), QPointF(-13, 8), QPointF(-1, 11) }));
			p.drawPolygon(QPolygonF({ QPointF(1, -7), QPointF(13, -10), QPointF(13, 8), QPointF(1, 11) }));
		}
	}

	bool mSearch;
	QString mInitial;
	bool mRunning[PARTS] = {};
	bool mDone[PARTS] = {};
	double mDoneAt[PARTS] = {};
	double mFar[PARTS] = {};
	double mShown[PARTS] = {};	// follows mFar without jumps
	std::vector<double> mBirths[PARTS];	// when each friend, link, channel... appears
	double mSide = 0;	// 1: the user is on the left, the channels on the right
	double mNow = 0;	// seconds
	QElapsedTimer mClock;
	int mTimer = 0;
};
