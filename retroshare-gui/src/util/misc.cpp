/*******************************************************************************
 * util/misc.cpp                                                               *
 *                                                                             *
 * Copyright (c) 2008, defnax           <retroshare.project@gmail.com>         *
 * Copyright (C) 2006  Christophe Dumez                                        *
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

#include "misc.h"

#include "util/rsdebug.h"

#include <QApplication>
#include <QBuffer>
#include <QByteArray>
#include <QDir>
#include <QFileDialog>
#include <QFontDialog>
#include <QMessageBox>
#include <QStorageInfo>
#include <QString>

#include <time.h>

// return best userfriendly storage unit (B, KiB, MiB, GiB, TiB)
// use Binary prefix standards from IEC 60027-2
// see http://en.wikipedia.org/wiki/Kilobyte
// value must be given in bytes
QString misc::friendlyUnit(float val)
{
    if(val < 0) {
        return tr("Unknown", "Unknown (size)");
    }
    const QString units[6] = {tr(" B", "bytes"), tr(" KB", "kilobytes (1024 bytes)"), tr(" MB", "megabytes (1024 kilobytes)"), tr(" GB", "gigabytes (1024 megabytes)"), tr(" TB", "terabytes (1024 gigabytes)"), tr(" PB", "petabytes (1024 terabytes)") };
    for(unsigned int i=0; i<6; ++i) {
        if (val < 1024.) {
            return QString(QByteArray::number(val, 'f', 1)) + units[i];
        }
        val /= 1024.;
    }
    return  QString(QByteArray::number(val, 'f', 1)) + tr(" TB", "terabytes (1024 gigabytes)");
}

QString misc::fingerPrintStyleSplit(const QString& in)
{
	QString rest = in ;
	QString res ;

	if(in.isNull())
		return in ;

	for(int i=0;i<in.length();i+=4)
		res += rest.mid(i,4)+' ' ;

	return res.left(res.length()-1) ;
}

bool misc::confirmFarWriteChunkStrategy(QWidget *parent, const QString& partialsDirectory)
{
#ifdef WINDOWS_SYS
    // libretroshare marks every partial file as sparse, which NTFS and ReFS honour. The FAT family
    // (FAT, FAT32, exFAT) has no sparse files. Nothing is asked when the filesystem is unknown.
    const QString fileSystem = QString::fromLatin1(QStorageInfo(partialsDirectory).fileSystemType()).toUpper();

    if(!fileSystem.contains("FAT"))
        return true;

    return QMessageBox::Yes == QMessageBox::warning(parent, tr("Warning"), tr("The partials directory is on a filesystem without sparse file support (FAT32 or exFAT). Writing near the end of a large empty file (Random or Streaming) may hang the software for several seconds while the whole file is allocated. Do you want to use this option anyway (otherwise use \"Sequential\" or \"Progressive\")?"), QMessageBox::Yes, QMessageBox::No);
#else
    Q_UNUSED(parent);
    Q_UNUSED(partialsDirectory);
    return true;
#endif
}

bool misc::isPreviewable(QString extension)
{
    extension = extension.toUpper();
    if(extension == "3GP") return true;
    if(extension == "AAC") return true;
    if(extension == "AC3") return true;
    if(extension == "AIF") return true;
    if(extension == "AIFC") return true;
    if(extension == "AIFF") return true;
    if(extension == "ASF") return true;
    if(extension == "AU") return true;
    if(extension == "AVI") return true;
    if(extension == "FLAC") return true;
    if(extension == "FLV") return true;
    if(extension == "M4P") return true;
    if(extension == "M4A") return true;
    if(extension == "MOV") return true;
    if(extension == "MID") return true;
    if(extension == "MKV") return true;
    if(extension == "MP2") return true;
    if(extension == "MP3") return true;
    if(extension == "MP4") return true;
    if(extension == "MPC") return true;
    if(extension == "MPE") return true;
    if(extension == "MPEG") return true;
    if(extension == "MPG") return true;
    if(extension == "MPP") return true;
    if(extension == "OGG") return true;
    if(extension == "OGM") return true;
    if(extension == "QT") return true;
    if(extension == "RA") return true;
    if(extension == "RAM") return true;
    if(extension == "RM") return true;
    if(extension == "RMV") return true;
    if(extension == "RMVB") return true;
    if(extension == "SWA") return true;
    if(extension == "SWF") return true;
    if(extension == "VOB") return true;
    if(extension == "WAV") return true;
    if(extension == "WMA") return true;
    if(extension == "WMV") return true;
    if(extension == "WEBM") return true;
    if(extension == "WEBA") return true;
    return false;
}

// return qBittorrent config path
QString misc::qBittorrentPath()
{
    QString qBtPath = QDir::homePath()+QDir::separator()+QString::fromUtf8(".qbittorrent") + QDir::separator();
    // Create dir if it does not exist
    if(!QFile::exists(qBtPath)){
        QDir dir(qBtPath);
        dir.mkpath(qBtPath);
    }
    return qBtPath;
}

QString misc::findFileInDir(QString dir_path, QString fileName)
{
    QDir dir(dir_path);
    if(dir.exists(fileName)) {
        return dir.filePath(fileName);
    }
    QStringList subDirs = dir.entryList(QDir::Dirs);
    QString subdir_name;
    foreach(subdir_name, subDirs) {
        QString result = findFileInDir(dir.path()+QDir::separator()+subdir_name, fileName);
        if(!result.isNull()) {
            return result;
        }
    }
    return QString();
}

// Can't use template class for QString because >,< use unicode code for sorting
// which is not what a human would expect when sorting strings.
void misc::insertSortString(QList<QPair<int, QString> > &list, QPair<int, QString> value, Qt::SortOrder sortOrder)
{
    int i = 0;
    if(sortOrder == Qt::AscendingOrder) {
        while(i < list.size() and QString::localeAwareCompare(value.second, list.at(i).second) > 0) {
            ++i;
        }
    }else{
        while(i < list.size() and QString::localeAwareCompare(value.second, list.at(i).second) < 0) {
            ++i;
        }
    }
    list.insert(i, value);
}

float misc::getPluginVersion(QString filePath)
{
    QFile plugin(filePath);
    if(!plugin.exists()){
        qDebug("%s plugin does not exist, returning 0.0", filePath.toUtf8().data());
        return 0.0;
    }
    if(!plugin.open(QIODevice::ReadOnly | QIODevice::Text)){
        return 0.0;
    }
    float version = 0.0;
    while (!plugin.atEnd()){
        QByteArray line = plugin.readLine();
        if(line.startsWith("#VERSION: ")){
            line = line.split(' ').last();
            line.replace("\n", "");
            version = line.toFloat();
            qDebug("plugin %s version: %.2f", filePath.toUtf8().data(), version);
            break;
        }
    }
    return version;
}

// Take a number of seconds and return an user-friendly
// time duration like "1d 2h 10m".
QString misc::userFriendlyDuration(qlonglong seconds)
{
    if(seconds < 0) {
        return tr("Unknown");
    }
    if(seconds < 60) {
        return tr("< 1m", "< 1 minute");
    }
    int minutes = seconds / 60;
    if(minutes < 60) {
        return tr("%1 minutes","e.g: 10minutes").arg(minutes);
    }
    int hours = minutes / 60;
    minutes = minutes - hours*60;
    if(hours < 24) {
        return tr("%1h %2m", "e.g: 3hours 5minutes").arg(hours).arg(minutes);
    }
    int days = hours / 24;
    hours = hours - days * 24;
    if(days < 365) {
        return tr("%1d %2h", "e.g: 2days 10hours").arg(days).arg(hours);
    }
    int years = days / 365;
    days = days - years * 365;
    return tr("%1y %2d", "e.g: 2 years 2days ").arg(years).arg(days);
}

QString misc::timeRelativeToNow(uint32_t mtime)
{
	if( mtime == 0)
		return QString() ;

	time_t now = time(NULL) ;
	if(mtime > now)
		return misc::userFriendlyDuration(mtime - (int)now) + " (ahead of now)";
	else
		return misc::userFriendlyDuration(now - (int)mtime) ;
}

QString misc::userFriendlyUnit(double count, unsigned int decimal, double factor)
{
    if (count <= 0.0) {
        return "0";
    }

    int i;
    for (i = 0; i < 5; ++i) {
        if (count < factor) {
            break;
        }

        count /= factor;
    }

    QString unit;
    switch (i) {
    case 0:
        decimal = 0; // no decimal
        break;
    case 1:
        unit = tr("k", "e.g: 3.1 k");
        break;
    case 2:
        unit = tr("M", "e.g: 3.1 M");
        break;
    case 3:
        unit = tr("G", "e.g: 3.1 G");
        break;
    default: // >= 4
        unit = tr("T", "e.g: 3.1 T");
    }

    return QString("%1 %2").arg(count, 0, 'f', decimal).arg(unit);
}

QString misc::removeNewLine(const QString &text)
{
    return QString(text).replace("\n", " ");
}

QString misc::removeNewLine(const std::string &text)
{
    return QString::fromUtf8(text.c_str()).replace("\n", " ");
}

QString misc::removeNewLine(const std::wstring &text)
{
    return QString::fromStdWString(text).replace("\n", " ");
}

/*!
* Let's the user choose an avatar picture file, which is returned as a PNG thumbnail
* in a byte array
*
* return false, if the user canceled the dialog, otherwise true
*/
bool misc::getOpenAvatarPicture(QWidget *parent, QByteArray &image_data)
{
	QPixmap picture = getOpenThumbnailedPicture(parent, tr("Load avatar image"), 96, 96);

	if (picture.isNull())
		return false;

	// save image in QByteArray
	QBuffer buffer(&image_data);
	buffer.open(QIODevice::WriteOnly);
    picture.save(&buffer, "PNG"); // writes image into ba in PNG format

	return true;
}

/*!
 * Open a QFileDialog to let the user choose a picture file.
 * This picture is converted to a thumbnail and returned as a QPixmap.
 *
 * \return a null pixmap, if the user canceled the dialog, otherwise the chosen picture
 */
QPixmap misc::getOpenThumbnailedPicture(QWidget *parent, const QString &caption, int width, int height)
{
	// Let the user choose an picture file
	QString fileName;
	if (!getOpenFileName(parent, RshareSettings::LASTDIR_IMAGES, caption, tr("Pictures (*.png *.jpeg *.xpm *.jpg *.tiff *.gif *.webp)"), fileName))
		return QPixmap();

    // Read from disk, not through the FilesDefs pixmap cache: the file may have been edited since it was last picked.
    QPixmap picture(fileName);

    if(width > 0 && height > 0)
        return picture.scaledToHeight(height, Qt::SmoothTransformation).copy( 0, 0, width, height);
    else
        return picture;
}

bool misc::getOpenFileName(QWidget *parent, RshareSettings::enumLastDir type
                           , const QString &caption, const QString &filter
                           , QString &file, QFileDialog::Options options)
{
    QString lastDir = Settings->getLastDir(type);

#ifdef RS_NATIVEDIALOGS
    file = QFileDialog::getOpenFileName(parent, caption, lastDir, filter, NULL, QFileDialog::DontResolveSymlinks |                                    options);
#else
    file = QFileDialog::getOpenFileName(parent, caption, lastDir, filter, NULL, QFileDialog::DontResolveSymlinks | QFileDialog::DontUseNativeDialog | options);
#endif

    if (file.isEmpty())
        return false;

    lastDir = QFileInfo(file).absoluteDir().absolutePath();
    Settings->setLastDir(type, lastDir);

#ifdef WINDOWS_SYS
    // fix bug in Qt for Windows Vista and higher, convert path from native separators
    file = QDir::fromNativeSeparators(file);
#endif

    return true;
}

bool misc::getOpenFileNames(QWidget *parent, RshareSettings::enumLastDir type
                            , const QString &caption, const QString &filter
                            , QStringList &files, QFileDialog::Options options)
{
    QString lastDir = Settings->getLastDir(type);

#ifdef RS_NATIVEDIALOGS
    files = QFileDialog::getOpenFileNames(parent, caption, lastDir, filter, NULL, QFileDialog::DontResolveSymlinks |                                    options);
#else
    files = QFileDialog::getOpenFileNames(parent, caption, lastDir, filter, NULL, QFileDialog::DontResolveSymlinks | QFileDialog::DontUseNativeDialog | options);
#endif

    if (files.isEmpty())
        return false;

    lastDir = QFileInfo(*files.begin()).absoluteDir().absolutePath();
    Settings->setLastDir(type, lastDir);

#ifdef WINDOWS_SYS
    for (QStringList::iterator file = files.begin(); file != files.end(); ++file) {
        (*file) = QDir::fromNativeSeparators(*file);
    }
#endif

    return true;
}

// QDialog::exec() runs the native Windows dialog on the calling thread, open() in a thread of its own.
static void openFileDialog(QWidget *parent, RshareSettings::enumLastDir type
                           , const QString &caption, const QString &filter
                           , QFileDialog::FileMode mode, QFileDialog::Options options
                           , const std::function<void(const QStringList&)>& done)
{
    QFileDialog *dialog = new QFileDialog(parent, caption, Settings->getLastDir(type), filter);

    dialog->setFileMode(mode);
#ifdef RS_NATIVEDIALOGS
    dialog->setOptions(QFileDialog::DontResolveSymlinks |                                    options);
#else
    dialog->setOptions(QFileDialog::DontResolveSymlinks | QFileDialog::DontUseNativeDialog | options);
#endif

    QObject::connect(dialog, &QDialog::finished, dialog, [dialog,type,done](int result)
    {
        dialog->deleteLater();

        QStringList files = dialog->selectedFiles();

        if (result != QDialog::Accepted || files.isEmpty())
            return;

        Settings->setLastDir(type, QFileInfo(files.front()).absoluteDir().absolutePath());

#ifdef WINDOWS_SYS
        // fix bug in Qt for Windows Vista and higher, convert path from native separators
        for (QString& file: files)
            file = QDir::fromNativeSeparators(file);
#endif

        done(files);
    });

    dialog->open();
}

void misc::openFileNames(QWidget *parent, RshareSettings::enumLastDir type
                         , const QString &caption, const QString &filter
                         , const std::function<void(const QStringList&)>& done
                         , QFileDialog::Options options)
{
    openFileDialog(parent, type, caption, filter, QFileDialog::ExistingFiles, options, done);
}

void misc::openFileName(QWidget *parent, RshareSettings::enumLastDir type
                        , const QString &caption, const QString &filter
                        , const std::function<void(const QString&)>& done
                        , QFileDialog::Options options)
{
    openFileDialog(parent, type, caption, filter, QFileDialog::ExistingFile, options
                   , [done](const QStringList& files) { done(files.front()); });
}

void misc::openThumbnailedPicture(QWidget *parent, const QString &caption, int width, int height
                                  , const std::function<void(const QPixmap&)>& done)
{
    openFileDialog(parent, RshareSettings::LASTDIR_IMAGES, caption, tr("Pictures (*.png *.jpeg *.xpm *.jpg *.tiff *.gif *.webp)")
                   , QFileDialog::ExistingFile, QFileDialog::Options()
                   , [width,height,done](const QStringList& files)
    {
        // Read from disk, not through the FilesDefs pixmap cache: the file may have been edited since it was last picked.
        QPixmap picture(files.front());

        if (width > 0 && height > 0)
            picture = picture.scaledToHeight(height, Qt::SmoothTransformation).copy( 0, 0, width, height);

        if (!picture.isNull())
            done(picture);
    });
}

bool misc::getSaveFileName(QWidget *parent, RshareSettings::enumLastDir type
													 , const QString &caption , const QString &filter
													 , QString &file, QString *selectedFilter
													 , QFileDialog::Options options)
{
    QString lastDir = Settings->getLastDir(type) + "/" + file;

#ifdef RS_NATIVEDIALOGS
    file = QFileDialog::getSaveFileName(parent, caption, lastDir, filter, selectedFilter,                                    options);
#else
    file = QFileDialog::getSaveFileName(parent, caption, lastDir, filter, selectedFilter, QFileDialog::DontUseNativeDialog | options);
#endif

    if (file.isEmpty())
        return false;

    lastDir = QFileInfo(file).absoluteDir().absolutePath();
    Settings->setLastDir(type, lastDir);

	return true;
}

QFont misc::getFont(bool *ok, const QFont &initial, QWidget *parent, const QString &title)
{
#ifdef RS_NATIVEDIALOGS
		return QFontDialog::getFont(ok, initial, parent, title);
#else
		return QFontDialog::getFont(ok, initial, parent, title, QFontDialog::DontUseNativeDialog);
#endif
}

QString misc::getExistingDirectory(QWidget *parent, const QString &caption, const QString &dir)
{
#ifdef RS_NATIVEDIALOGS
		return QFileDialog::getExistingDirectory(parent, caption, dir, QFileDialog::ShowDirsOnly | QFileDialog::DontResolveSymlinks);
#else
		return QFileDialog::getExistingDirectory(parent, caption, dir, QFileDialog::DontUseNativeDialog | QFileDialog::ShowDirsOnly | QFileDialog::DontResolveSymlinks);
#endif
}

/*!
 * Clear a Layout content
 * \param layout: Layout to Clear
 */
void misc::clearLayout(QLayout * layout) {
	if (! layout)
		return;

	while (auto item = layout->takeAt(0))
	{
		//First get all pointers, else item may be deleted when last object removed and get SIGSEGV
		auto *widget = item->widget();
		auto *spacer = item->spacerItem();
		//Then Clear Layout
		clearLayout(item->layout());
		//Last clear objects
		if (widget)
			widget->deleteLater();
		if (spacer)
			delete spacer;

		//delete item;//Auto deleted by Qt.
	}
}

QSizeF misc::getFontSizeFactor(const QString &group, const qreal defaultFactor /*= 1.0*/)
{
	static qreal appFontWidth  = QFontMetrics(QApplication::font()).maxWidth();
	static qreal appFontHeight = QFontMetrics(QApplication::font()).height();
	qreal factor = Settings->valueFromGroup("FontHeighFactor",group,defaultFactor).toReal();
	return QSizeF(appFontWidth*factor,appFontHeight*factor);
}

#include <QEvent>
#include <QFileIconProvider>
#include <QFileInfo>
#include <QHash>
#include <QIcon>
#include <QMimeDatabase>
#include <QMimeType>
#include <QMutex>

/* Type and icon of a file in a file dialog, from its name only. Qt's own provider reads the start of each file to match
 * its content (QMimeDatabase::MatchDefault); a non-native dialog does that on the GUI thread for each file its directory
 * watcher reports changed, one disk read per file: a second at a time in a directory where downloads are written.
 * A directory picker does not show its files, so it does not look up their icons or types either: the first lookup of
 * each icon name in the theme costs thousands of file checks, about 2 s on the GUI thread when the dialog opens, and the
 * description of each file type is read from its own file of the system's MIME database. */
namespace {

class FileTypeByNameProvider : public QFileIconProvider
{
public:
	explicit FileTypeByNameProvider(bool fileIcons) : mFileIcons(fileIcons) {}

	QIcon icon(const QFileInfo& info) const override
	{
		if(!mFileIcons && info.isFile())
			return QFileIconProvider::icon(QFileIconProvider::File);

#if !defined(Q_OS_WIN) && !defined(Q_OS_MACOS)
		// Windows and macOS give the system's icon for the name; here Qt would match the content
		if(info.isFile())
		{
			const QMimeType mime = mMimeDb.mimeTypeForFile(info.fileName(), QMimeDatabase::MatchExtension);
			return themeIcon(mime);
		}
#endif
		return QFileIconProvider::icon(info);
	}

	QString type(const QFileInfo& info) const override
	{
		if(!info.isFile())
			return QFileIconProvider::type(info);

		if(!mFileIcons)
			return QString();	// not shown

		const QMimeType mime = mMimeDb.mimeTypeForFile(info.fileName(), QMimeDatabase::MatchExtension);
		return mime.comment().isEmpty() ? mime.name() : mime.comment();
	}

private:
#if !defined(Q_OS_WIN) && !defined(Q_OS_MACOS)
	/* The theme's icon for a type, looked up once: a name the theme does not have costs thousands of file checks at each
	 * lookup, and a dialog asks for one icon per file, again at each change of its directory. */
	QIcon themeIcon(const QMimeType& mime) const
	{
		const QString key = QIcon::themeName() + '/' + mime.name();
		{
			QMutexLocker lock(&mIconsMtx);	// asked by the dialog and by the thread that reads the directory
			const auto it = mIcons.constFind(key);
			if(it != mIcons.constEnd())
				return *it;
		}

		QIcon icon = QIcon::fromTheme(mime.iconName());
		if(icon.isNull())
			icon = QIcon::fromTheme(mime.genericIconName());
		if(icon.isNull())
			icon = QFileIconProvider::icon(QFileIconProvider::File);

		QMutexLocker lock(&mIconsMtx);
		mIcons.insert(key, icon);
		return icon;
	}

	mutable QMutex mIconsMtx;
	mutable QHash<QString, QIcon> mIcons;	// by theme and type, the icon of any file included
#endif

	const bool mFileIcons;	// false in a directory picker
	QMimeDatabase mMimeDb;
};

// Gives a provider above to each file dialog when it is polished, before it is shown, and again when it is shown in case
// its options were set after the polish
class FileDialogIconHook : public QObject
{
public:
	explicit FileDialogIconHook(QObject* parent) : QObject(parent) {}

	bool eventFilter(QObject* watched, QEvent* event) override
	{
		if(event->type() == QEvent::Polish || event->type() == QEvent::Show)
			if(QFileDialog* dialog = qobject_cast<QFileDialog*>(watched))
			{
				static FileTypeByNameProvider withFileIcons(true);
				static FileTypeByNameProvider directoryPicker(false);

				QFileIconProvider* provider = dialog->testOption(QFileDialog::ShowDirsOnly) ? &directoryPicker : &withFileIcons;
				if(dialog->iconProvider() != provider)
					dialog->setIconProvider(provider);
			}
		return false;
	}
};

} // namespace

void misc::useFileTypesFromNames(QCoreApplication* app)
{
	app->installEventFilter(new FileDialogIconHook(app));
}
