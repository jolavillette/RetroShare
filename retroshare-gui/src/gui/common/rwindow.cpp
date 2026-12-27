/*******************************************************************************
 * retroshare-gui/src/gui/common/rwindow.cpp                                   *
 *                                                                             *
 * Copyright (c) 2006-2007, crypton                                            *
 * Copyright (c) 2006, Matt Edman, Justin Hipple                               *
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

#include <QPoint>
#include <QSize>
#include <QShortcut>
#include <QByteArray>
#include <QDataStream>
#include <QGuiApplication>
#include <QKeySequence>
#include <QScreen>
#include <rshare.h>
#include "rwindow.h"


/** Default constructor. */
RWindow::RWindow(QString name, QWidget *parent, Qt::WindowFlags flags)
 : QMainWindow(parent, flags)
{
  _name     = name;
  m_bSaveStateOnClose = false;
}

/** Destructor. */
RWindow::~RWindow()
{
  saveWindowState();
}

/** Associates a shortcut key sequence with a slot. */
void
RWindow::setShortcut(QString shortcut, const char *slot)
{
  rApp->createShortcut(QKeySequence(shortcut), this, this, slot);
}

/** Saves the size and location of the window. */
void
RWindow::saveWindowState()
{
  if (m_bSaveStateOnClose == false) {
    // nothing to save
    return;
  }

#if QT_VERSION >= 0x040200
  saveSetting("Geometry", saveGeometry());
#else
  saveSetting("Size", size());
  saveSetting("Position", pos());
#endif
}

/** Reads the normal geometry and the maximized state of a window from a
 * geometry saved by QWidget::saveGeometry() (format versions 1 to 3). */
static bool readSavedGeometry(const QByteArray& geo, QRect& normal, bool& maximized)
{
  QDataStream stream(geo);
  stream.setVersion(QDataStream::Qt_4_0);

  quint32 magic = 0;
  quint16 major = 0, minor = 0;
  stream >> magic >> major >> minor;
  if (stream.status() != QDataStream::Ok || magic != 0x1D9D0CB || major < 1 || major > 3)
    return false;

  QRect frame;
  qint32 screenNumber = 0;
  quint8 max = 0, full = 0;
  stream >> frame >> normal >> screenNumber >> max >> full;
  if (stream.status() != QDataStream::Ok || !normal.isValid())
    return false;

  maximized = max != 0;
  return true;
}

/** Restores the last size and location of the window. */
void
RWindow::restoreWindowState()
{
    m_bSaveStateOnClose = true; // now we save the window state on close

#if QT_VERSION >= 0x040200
  QByteArray geo = getSetting("Geometry", QByteArray()).toByteArray();
  /* restoreGeometry() refuses a geometry saved on a screen whose width differs
   * too much from the current one (another screen, or another display scale):
   * the window then keeps the size and the maximized state it was left with,
   * within the screen, and without a saved geometry it gets its first-start size. */
  bool restored = !geo.isEmpty() && restoreGeometry(geo);
  QRect normal;
  bool maximized = false;
  if (!restored && !geo.isEmpty() && readSavedGeometry(geo, normal, maximized))
  {
    QScreen *screen = QGuiApplication::screenAt(normal.center());
    if (!screen)
      screen = QGuiApplication::primaryScreen();

    QSize size = normal.size();
    if (screen)
    {
      QRect avail = screen->availableGeometry();
      size = size.boundedTo(avail.size()).expandedTo(minimumSize());
      if (avail.contains(QRect(normal.topLeft(), size)))
        move(normal.topLeft());
    }
    resize(size);
    if (maximized)
      setWindowState(windowState() | Qt::WindowMaximized);
    restored = true;
  }
  if (!restored)
  {
    adjustSize();
    QRect rect = geometry();
    int h = fontMetrics().height()*40;
    if (rect.height()<h)
    {
      rect.setHeight(h);
      setGeometry(rect);
    }

    /* adjustSize() keeps a new window within 2/3 of the screen width, which can
     * be less than its content needs (the toolbar and the Home page of the main
     * window on a 1024 px wide screen). The window takes the width of its size
     * hint when the free area of its screen holds it, else it opens maximized. */
    int w = sizeHint().width();
    if (w > width())
    {
      QScreen *scr = screen();
      if (scr && w > scr->availableGeometry().width())
        setWindowState(windowState() | Qt::WindowMaximized);
      else
        resize(w, height());
    }
  }
#else
  QRect screen = QDesktopWidget().availableGeometry();

  /* Restore the window size. */
  QSize size = getSetting("Size", QSize()).toSize();
  if (!size.isEmpty()) {
    size = size.boundedTo(screen.size());
    resize(size);
  }

  /* Restore the window position. */
  QPoint pos = getSetting("Position", QPoint()).toPoint();
  if (!pos.isNull() && screen.contains(pos)) {
    move(pos);
  }
#endif
}

/** Gets the saved value of a property associated with this window object.
 * If no value was saved, the default value is returned. */
QVariant
RWindow::getSetting(QString setting, QVariant defaultValue)
{
  RSettings settings(_name);
  return settings.value(setting, defaultValue);
}

/** Saves a value associated with a property name for this window object. */
void
RWindow::saveSetting(QString prop, QVariant value)
{
  RSettings settings(_name);
  settings.setValue(prop, value);
}

/** Overloaded QWidget::setVisible(). If this window is already visible and
 * <b>visible</b> is true, this window will be brought to the top and given 
 * focus. If <b>visible</b> is false, then the window state will be saved and
 * this window will be hidden. */
void
RWindow::setVisible(bool visible)
{
  if (visible) {
    /* Bring the window to the top, if it's already open. Otherwise, make the
     * window visible. */
    if (isVisible()) {
      activateWindow();
      setWindowState((windowState() & ~Qt::WindowMinimized) | Qt::WindowActive);
      raise();
    } else {
      restoreWindowState();
    }
  } else {
    /* Save the last size and position of this window. */
    saveWindowState();
  }
  QMainWindow::setVisible(visible);
}

