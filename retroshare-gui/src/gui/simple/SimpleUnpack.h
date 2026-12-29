/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleUnpack.h                                *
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

// Unpacking of the downloaded archives (7z, zip, rar, tar) into a folder beside them, with libarchive.
//
// An archive comes from an unknown person: only its plain files are written, always inside the new folder, never
// more than the archive announces nor than the disk can take, and nothing remains of an archive that fails.

#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QRegularExpression>
#include <QSet>
#include <QStorageInfo>
#include <QStringList>
#include <QThread>
#include <atomic>
#include <functional>
#include <map>
#include <memory>
#include <vector>

#ifdef RS_SIMPLE_ARCHIVES
#include <archive.h>
#include <archive_entry.h>
#endif

namespace SimpleUnpack
{

enum class Result { DONE, NOT_WANTED, PASSWORD, DAMAGED, UNSUPPORTED, NO_SPACE, NOT_WRITTEN, STOPPED };

/// Of an archive in several files: 1 for the first one, the others are read with it. 0: a single file.
inline int volumeOf(const QString& file, QString *base = nullptr)
{
	static const QRegularExpression part("^(.*)\\.part(\\d{1,4})\\.rar$", QRegularExpression::CaseInsensitiveOption),
	    old("^(.*)\\.r(\\d{2})$", QRegularExpression::CaseInsensitiveOption),
	    cut("^(.*\\.(?:7z|zip))\\.(\\d{3})$", QRegularExpression::CaseInsensitiveOption);
	for(const QRegularExpression *rx: { &part, &old, &cut })
	{
		const QRegularExpressionMatch m = rx->match(file);
		if(!m.hasMatch())
			continue;
		if(base)
			*base = m.captured(1);
		return m.captured(2).toInt() + (rx == &old? 2 : 0);	// name.rar comes before name.r00
	}
	return 0;
}

/// True for a file to unpack: not for the second file of an archive in several files.
inline bool isArchive(const QString& path)
{
	static const QRegularExpression known("\\.(7z|zip|rar|tar|tgz|tbz2|txz|tar\\.(gz|bz2|xz)|(7z|zip)\\.001)$", QRegularExpression::CaseInsensitiveOption);
	return known.match(path).hasMatch() && volumeOf(QFileInfo(path).fileName()) <= 1;
}

/// The files of an archive, in their order, as far as they are on the disk.
inline QStringList volumes(const QString& path)
{
	const QFileInfo f(path);
	QStringList files = { path };
	QString base;
	const int first = volumeOf(f.fileName(), &base);
	const bool rar = f.suffix().compare("rar", Qt::CaseInsensitive) == 0;
	if(!first && !rar)
		return files;
	if(!first)
		base = f.completeBaseName();

	std::map<int,QString> others;
	for(const QString& name: f.dir().entryList(QDir::Files | QDir::Hidden))
	{
		QString its_base;
		const int n = volumeOf(name, &its_base);
		const bool same_kind = first? f.fileName().contains(".part", Qt::CaseInsensitive) == name.contains(".part", Qt::CaseInsensitive)
		                            : QRegularExpression("\\.r\\d{2}$", QRegularExpression::CaseInsensitiveOption).match(name).hasMatch();
		if(n > 1 && same_kind && its_base.compare(base, Qt::CaseInsensitive) == 0)
			others[n] = f.dir().filePath(name);
	}
	for(int n = 2; others.count(n); ++n)
		files << others[n];
	return files;
}

/// Where the archive is unpacked: a folder of its name, beside it. It exists once the archive is unpacked.
inline QString folderOf(const QString& path)
{
	static const QRegularExpression ending("(\\.part\\d+)?\\.(7z|zip|rar|tar|tgz|tbz2|txz|tar\\.(gz|bz2|xz)|(7z|zip)\\.001)$", QRegularExpression::CaseInsensitiveOption);
	QString name = QFileInfo(path).fileName();
	name.remove(ending);
	while(name.endsWith('.') || name.endsWith(' '))
		name.chop(1);
	return QFileInfo(path).absolutePath() + '/' + (name.isEmpty()? "archive" : name);
}

/// The folder being filled; its name starts with a dot: it is not shared.
inline QString unfinishedFolderOf(const QString& path)
{
	const QFileInfo f(folderOf(path));
	return f.absolutePath() + "/." + f.fileName() + ".extracting";
}

/// The path of a file of an archive, one text per folder, without what no system or no user wants. Empty: not written.
inline QStringList cleanPath(QString path)
{
	static const QSet<QString> junk = { "__macosx", ".ds_store", "thumbs.db", "desktop.ini" };
	static const QRegularExpression forbidden("[\\x00-\\x1f<>:\"|?*]"), device("^(con|prn|aux|nul|com\\d|lpt\\d)(\\.|$)", QRegularExpression::CaseInsensitiveOption);
	static const int LONGEST = 80;	// characters: 240 bytes at most, the systems take 255
	QStringList parts;
	for(QString part: path.replace('\\', '/').split('/'))
	{
		part.replace(forbidden, "_");
		if(junk.contains(part.toLower()))
			return QStringList();
		if(part == "..")
			return QStringList();
		while(part.endsWith('.') || part.endsWith(' '))
			part.chop(1);
		if(part.isEmpty())
			continue;
		if(device.match(part).hasMatch())
			part.prepend('_');
		if(part.toUtf8().size() > 240)
		{
			const QString suffix = QFileInfo(part).suffix().left(10);
			part = part.left(LONGEST - 11) + (suffix.isEmpty()? QString() : '.' + suffix);
		}
		parts << part;
	}
	return parts;
}

/// A program or a script: an archive with one is never unpacked without being asked.
inline bool isProgram(const QString& file)
{
	static const QSet<QString> programs = { "exe", "msi", "bat", "cmd", "com", "scr", "pif", "lnk", "ps1", "vbs", "js", "jse", "wsf", "hta",
	                                        "jar", "sh", "app", "dmg", "pkg", "deb", "rpm", "appimage", "apk", "desktop", "url" };
	return programs.contains(QFileInfo(file).suffix().toLower());
}

#ifdef RS_SIMPLE_ARCHIVES

/// The files of an archive read as one.
class Reader
{
public:
	explicit Reader(const QStringList& files): mAt(0), mSize(0), mBuffer(1 << 18, 0), mArchive(archive_read_new())
	{
		for(const QString& f: files)
		{
			mFiles.push_back(std::unique_ptr<QFile>(new QFile(f)));
			mFiles.back()->open(QIODevice::ReadOnly);
			mSize += mFiles.back()->size();
		}
		// Not all that libarchive knows: some of its filters start other programs.
		archive_read_support_filter_gzip(mArchive);
		archive_read_support_filter_bzip2(mArchive);
		archive_read_support_filter_xz(mArchive);
		archive_read_support_format_7zip(mArchive);
		archive_read_support_format_zip(mArchive);
		archive_read_support_format_rar(mArchive);
		archive_read_support_format_rar5(mArchive);
		archive_read_support_format_tar(mArchive);
		archive_read_set_read_callback(mArchive, read);
		archive_read_set_seek_callback(mArchive, seek);
		archive_read_set_skip_callback(mArchive, skip);
		archive_read_set_callback_data(mArchive, this);
	}
	~Reader() { archive_read_free(mArchive); }
	Reader(const Reader&) = delete;
	Reader& operator=(const Reader&) = delete;

	bool open() { return archive_read_open1(mArchive) >= ARCHIVE_WARN; }
	operator archive*() { return mArchive; }

	/// Why the last call failed.
	Result failure()
	{
		const QString text = QString::fromUtf8(archive_error_string(mArchive)).toLower();
		if(archive_read_has_encrypted_entries(mArchive) > 0 || text.contains("encrypt") || text.contains("passphrase"))
			return Result::PASSWORD;
		return text.contains("unsupported") || text.contains("not supported") || text.contains("unrecognized archive")? Result::UNSUPPORTED : Result::DAMAGED;
	}

private:
	static la_ssize_t read(archive *, void *me, const void **data)
	{
		Reader& r = *static_cast<Reader*>(me);
		qint64 at = r.mAt;
		*data = r.mBuffer.constData();
		for(const auto& f: r.mFiles)
		{
			if(at >= f->size())
			{
				at -= f->size();
				continue;
			}
			if(!f->seek(at))
				return -1;
			const qint64 n = f->read(r.mBuffer.data(), r.mBuffer.size());
			if(n > 0)
				r.mAt += n;
			return n;
		}
		return 0;
	}
	static la_int64_t seek(archive *, void *me, la_int64_t to, int from)
	{
		Reader& r = *static_cast<Reader*>(me);
		to += from == SEEK_CUR? r.mAt : from == SEEK_END? r.mSize : 0;
		r.mAt = qBound(qint64(0), qint64(to), r.mSize);
		return r.mAt;
	}
	static la_int64_t skip(archive *, void *me, la_int64_t n)
	{
		Reader& r = *static_cast<Reader*>(me);
		n = qBound(qint64(0), qint64(n), r.mSize - r.mAt);
		r.mAt += n;
		return n;
	}

	std::vector<std::unique_ptr<QFile>> mFiles;
	qint64 mAt, mSize;
	QByteArray mBuffer;
	archive *mArchive;
};

inline QString nameOf(archive_entry *entry)
{
	if(const char *utf8 = archive_entry_pathname_utf8(entry))
		return QString::fromUtf8(utf8);
	const QByteArray raw(archive_entry_pathname(entry));
	const QString text = QString::fromUtf8(raw);
	return text.contains(QChar::ReplacementCharacter)? QString::fromLatin1(raw) : text;
}

/// wanted: told the names of the files before anything is written, false to leave the archive as it is.
/// done: percent.
inline Result unpack(const QString& path, const std::function<bool(const QStringList&)>& wanted, std::atomic<int>& done, const std::atomic<bool>& stop)
{
	static const qint64 KEPT_FREE = 500ll * 1000 * 1000;	// for the rest of the system
	static const size_t MOST_FILES = 50000;
	const QStringList files = volumes(path);
	const QString folder = folderOf(path), unfinished = unfinishedFolderOf(path);

	// What is in it.
	std::vector<QStringList> paths;	// one per entry
	QStringList names;
	qint64 total = 0;
	{
		Reader in(files);
		if(!in.open())
			return in.failure();
		archive_entry *entry = nullptr;
		for(int r; (r = archive_read_next_header(in, &entry)) != ARCHIVE_EOF; )
		{
			if(stop)
				return Result::STOPPED;
			if(r < ARCHIVE_WARN || paths.size() > MOST_FILES)
				return in.failure();
			if(archive_entry_is_encrypted(entry))
				return Result::PASSWORD;
			paths.push_back(archive_entry_filetype(entry) == AE_IFREG && !archive_entry_hardlink(entry)? cleanPath(nameOf(entry)) : QStringList());
			if(!paths.back().isEmpty())
			{
				names << paths.back().last();
				total += archive_entry_size(entry);
			}
		}
	}
	if(names.isEmpty())
		return Result::DAMAGED;
	if(!wanted(names))
		return Result::NOT_WANTED;
	if(QStorageInfo(QFileInfo(path).absolutePath()).bytesAvailable() - KEPT_FREE < total)
		return Result::NO_SPACE;

	// "rock/pink_floyd/the_wall/" before each name says nothing: the folder has the name of the archive.
	for(bool same = true; same; )
	{
		QString first;
		for(const QStringList& p: paths)
			if(!p.isEmpty())
			{
				first = first.isEmpty()? p.first() : first;
				same = same && p.size() > 1 && p.first() == first;
			}
		if(same)
			for(QStringList& p: paths)
				if(!p.isEmpty())
					p.removeFirst();
	}

	QDir(unfinished).removeRecursively();	// of a run that was cut
	struct Cleaner { QString dir; ~Cleaner() { if(!dir.isEmpty()) QDir(dir).removeRecursively(); } } cleaner = { unfinished };
	if(!QDir().mkpath(unfinished))
		return Result::NOT_WRITTEN;

	Reader in(files);
	if(!in.open())
		return in.failure();
	qint64 written = 0;
	size_t n = 0;
	archive_entry *entry = nullptr;
	for(int r; (r = archive_read_next_header(in, &entry)) != ARCHIVE_EOF; ++n)
	{
		if(r < ARCHIVE_WARN)
			return in.failure();
		if(n >= paths.size())
			return Result::DAMAGED;
		if(paths[n].isEmpty())
			continue;

		QString to = unfinished + '/' + paths[n].join('/');
		if(!QDir().mkpath(QFileInfo(to).absolutePath()))
			return Result::NOT_WRITTEN;
		for(int copy = 2; QFileInfo::exists(to); ++copy)	// names that differ by their case only
			to = unfinished + '/' + paths[n].join('/') + QString(" (%1)").arg(copy) + (QFileInfo(to).suffix().isEmpty()? QString() : '.' + QFileInfo(paths[n].last()).suffix());
		QFile out(to);
		if(!out.open(QIODevice::WriteOnly))
			return Result::NOT_WRITTEN;

		const void *data = nullptr;
		size_t size = 0;
		la_int64_t at = 0;
		while((r = archive_read_data_block(in, &data, &size, &at)) != ARCHIVE_EOF)
		{
			if(stop)
				return Result::STOPPED;
			if(r != ARCHIVE_OK)	// a warning here is a wrong checksum
				return in.failure();
			written += size;
			if(written > total || at + qint64(size) > total)	// more than announced: made to fill the disk
				return Result::DAMAGED;
			if((at != out.pos() && !out.seek(at)) || out.write(static_cast<const char*>(data), size) != qint64(size))
				return Result::NOT_WRITTEN;
			done = total? int(written * 100 / total) : 100;
		}
		if(!out.flush())
			return Result::NOT_WRITTEN;
	}
	if(n < paths.size())
		return Result::DAMAGED;

	// An antivirus may hold a file for a moment.
	for(int tries = 0; tries < 10; ++tries, QThread::msleep(300))
		if(QDir().rename(unfinished, folder))
		{
			cleaner.dir.clear();
			return Result::DONE;
		}
	return Result::NOT_WRITTEN;
}

#endif // RS_SIMPLE_ARCHIVES

}
