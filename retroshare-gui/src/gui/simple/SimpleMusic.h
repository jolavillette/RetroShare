/*******************************************************************************
 * retroshare-gui/src/gui/simple/SimpleMusic.h                                 *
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

#include <QFileInfo>
#include <QHash>
#include <QRegularExpression>
#include <QSet>
#include <QString>
#include <QStringList>

#include <algorithm>
#include <map>
#include <set>
#include <tuple>
#include <vector>

/// Which song of which album a music file is, from its name; and the songs of an album, from its page on Wikipedia.
/// Only text here: no network, no window.
namespace SimpleMusic
{

struct Album
{
	QString title, artist, year, kind;	// kind: "studio", "live"..., as its page says it
	QStringList tracks;

	// As key() gives them: a file is compared with dozens of albums. Set by prepare().
	QString titleKey, artistKey;
	QStringList trackKeys, plainTrackKeys, shortTrackKeys, looseTrackKeys;	// plain: without what is in brackets; short: without a second name
	void prepare();

	bool studio() const { return kind.contains("studio", Qt::CaseInsensitive); }
};

inline bool isAudio(const QString& file)
{
	static const QSet<QString> audio = { "mp3", "flac", "ogg", "oga", "m4a", "m4b", "aac", "wav", "wma", "opus", "ape", "alac", "aiff", "mka" };
	return audio.contains(QFileInfo(file).suffix().toLower());
}

inline bool isVideo(const QString& file)
{
	static const QSet<QString> video = { "mkv", "mp4", "avi", "m4v", "mov", "mpg", "mpeg", "wmv", "webm", "ts", "m2ts", "vob",
	                                     "ogm", "ogv", "flv", "divx", "iso" };
	return video.contains(QFileInfo(file).suffix().toLower());
}

inline bool isLossless(const QString& file)
{
	static const QSet<QString> lossless = { "flac", "wav", "ape", "alac", "aiff" };
	return lossless.contains(QFileInfo(file).suffix().toLower());
}

inline bool isArchive(const QString& file)
{
	static const QSet<QString> archives = { "rar", "zip", "7z", "tar", "tgz" };
	return archives.contains(QFileInfo(file).suffix().toLower());
}

/// Too large for one song, but for the masters of a studio.
inline bool isLarge(const QString& file, quint64 size)
{
	return size > (isLossless(file)? 130ull : 35ull) * 1000 * 1000;
}

/// To compare names: no case, accent, punctuation nor article in front; "L'Auvergnat" is one word.
inline QString key(const QString& text)
{
	QString out;
	for(const QChar c: text.normalized(QString::NormalizationForm_KD).toLower())
		if(c.isLetterOrNumber())
			out += c;
		else if(c == '&')
			out += " and ";
		else if(c != '\'' && c != QChar(0x2019) && c != QChar(0x02BC) && c.category() != QChar::Mark_NonSpacing)
			out += ' ';
	out = out.simplified();
	static const QRegularExpression article("^(the|a|an|le|la|les|un|une) (?=.)");
	return out.remove(article);
}

/// "Another Brick in the Wall, Part II", "... (Part Two)", "... Pt. 2" and "... 2" are one song. Takes what key() gives.
inline QString loose(const QString& key)
{
	static const QHash<QString,QString> same = { { "part", "" }, { "parts", "" }, { "pt", "" }, { "pts", "" }, { "i", "1" }, { "ii", "2" }, { "iii", "3" }, { "iv", "4" },
	    { "one", "1" }, { "two", "2" }, { "three", "3" }, { "four", "4" } };
	QStringList words;
	for(const QString& w: key.split(' ', Qt::SkipEmptyParts))
	{
		const QString to = same.value(w, w);
		if(!to.isEmpty())
			words << to;
	}
	return words.join(' ');
}

inline QString withoutBrackets(const QString& text)
{
	static const QRegularExpression brackets("\\s*(\\([^)]*\\)|\\[[^\\]]*\\])");
	QString t = text;
	return t.remove(brackets).trimmed();
}

/// "La Première Fille… (qu'on a pris dans ses bras)", "Je suis un voyou « La Tramontane »": files have the first name only.
inline QString shortName(const QString& text)
{
	static const QRegularExpression second(QString::fromUtf8("\\s*(…|\\.\\.\\.|[«“\"]| / ).*$"));
	QString t = withoutBrackets(text);
	return t.remove(second);
}

inline void Album::prepare()
{
	titleKey = key(withoutBrackets(title));
	artistKey = key(artist);
	trackKeys.clear();
	plainTrackKeys.clear();
	shortTrackKeys.clear();
	looseTrackKeys.clear();
	for(const QString& t: tracks)
	{
		trackKeys << key(t);
		plainTrackKeys << key(withoutBrackets(t));
		shortTrackKeys << key(shortName(t));
		looseTrackKeys << loose(key(t));
	}
}

/// The disc and the track a name says, 0 when it does not: "[CD2] 08 - ", "2-08 - ", "02 08 ", "208. ", "B2 ".
struct Numbers { int disc = 0, track = 0; };
inline Numbers numbersOf(const QString& file)
{
	static const QRegularExpression disc("(?:\\b|_)(?:cd|disc|disk|disque)[ ._-]*0*([1-9])(?!\\d)", QRegularExpression::CaseInsensitiveOption),
	    pair("(?:^|[\\s\\]_(])0?([1-9])[-. ](\\d{2})(?=[\\s._)-])"), hundreds("^([1-9])([0-4]\\d)(?=[\\s._)-])"), side("^([A-H])(\\d{1,2})(?=[\\s._)-])"),
	    first("^\\(?(\\d{1,2})(?=[\\s._)-])"), inside("(?:-\\s*|[\\])]\\s*|_)(\\d{1,2})(?=\\s*[\\s._)-])");
	const QString name = QFileInfo(file).completeBaseName();
	Numbers n;
	QRegularExpressionMatch m = disc.match(name);
	if(m.hasMatch())
		n.disc = m.captured(1).toInt();
	if(!n.disc)
	{
		m = side.match(name);
		if(m.hasMatch())
			return { m.captured(1)[0].unicode() - 'A' + 1, m.captured(2).toInt() };
		for(const QRegularExpression& rx: { pair, hundreds })
			if((m = rx.match(name)).hasMatch() && m.captured(2).toInt() > 0)
				return { m.captured(1).toInt(), m.captured(2).toInt() };
	}
	QString rest = name;
	rest.replace(disc, " ] ");	// the number of the disc is not the one of the song
	for(const QRegularExpression& rx: { first, inside })
		if((m = rx.match(rest)).hasMatch() && m.captured(1).toInt() > 0)
		{
			n.track = m.captured(1).toInt();
			return n;
		}
	return n;
}

/// stated: the name of the file says this album; whole: it is all of it, or one of its discs.
struct Place { bool stated = false, artist = false, whole = false; int track = -1; };

/// The song of the album a file is; -1 when it is none of them.
class FileName
{
public:
	/// What the name may say, part by part: "Pink floyd [The wall] 1-10 - One of my turns.flac" gives "pink floyd", "wall",
	/// "one of my turns".
	explicit FileName(const QString& file = QString()): mFile(file), mNumbers(numbersOf(file)), mAll(' ' + key(QFileInfo(file).completeBaseName()) + ' ')
	{
		static const QRegularExpression dashes("\\s+-\\s+|[\\[\\]]"), every("-|[\\[\\]()]");
		const QString name = QFileInfo(file).completeBaseName();
		QString spaced = name, cut = name;
		spaced.replace('_', ' ');
		cut.replace('_', " - ");

		QSet<QString> parts;
		for(const QString& way: { spaced, cut })
			for(const QRegularExpression& rx: { dashes, every })
				for(const QString& part: way.split(rx))
					parts << part.trimmed() << withoutBrackets(part);
		for(QString part: parts)
		{
			mParts.insert(key(part));
			mParts.insert(key(part.remove(number())));	// the number of the track, of the disc
		}
		mParts.remove(QString());
	}

	Place placeIn(const Album& a, quint64 size)
	{
		Place place;
		auto known = mKeys.constFind(a.artistKey);
		if(known == mKeys.constEnd())
		{
			Keys keys = { mParts, {} };	// with and without the artist in front
			if(!a.artistKey.isEmpty())
				for(const QString& part: mParts)
					if(part.startsWith(a.artistKey + ' '))
					{
						QString rest = part.mid(a.artistKey.length() + 1);
						keys.exact.insert(key(rest));
						keys.exact.insert(key(rest.remove(number())));
					}
			for(const QString& part: keys.exact)
				keys.loose.insert(loose(part));
			known = mKeys.insert(a.artistKey, keys);
		}
		const Keys& keys = known.value();

		// An album named after its artist: that name in a file says the artist only.
		place.artist = !a.artistKey.isEmpty() && mAll.contains(' ' + a.artistKey + ' ');
		static const QRegularExpression small_number("^\\d{1,3}$");	// "1" is an album of the Beatles, and a number in many names
		place.stated = a.titleKey != a.artistKey && keys.exact.contains(a.titleKey) && !small_number.match(a.titleKey).hasMatch();
		if(!place.stated && !place.artist)
			return place;

		// All of it: "The Wall" alone may be anything, a song of another one too.
		const bool sure = place.stated && (place.artist || a.titleKey.count(' ') >= 2);
		if(isArchive(mFile))
		{
			static const quint64 SMALLEST = 20ull * 1000 * 1000;
			place.whole = sure && size > SMALLEST;
			place.stated = place.whole;
			return place;
		}
		place.track = trackIn(a, keys);
		if(isLarge(mFile, size) && !mNumbers.track && (place.track < 0 || a.trackKeys[place.track] == a.titleKey))
		{
			place.whole = sure;
			place.track = -1;
		}
		if(place.track < 0 && !sure)
			place.stated = false;
		return place;
	}

private:
	struct Keys { QSet<QString> exact, loose; };

	int trackIn(const Album& a, const Keys& keys) const
	{
		int level = 0;
		for(const QStringList& tracks: { a.trackKeys, a.plainTrackKeys, a.shortTrackKeys, a.looseTrackKeys })	// "Time (live)" is "Time" when no song has its whole name
		{
			const QSet<QString>& names = ++level == 4? keys.loose : keys.exact;
			int title_song = -1;
			for(int i = 0; i < tracks.size(); ++i)
			{
				const QString& t = tracks[i];
				if(t.isEmpty() || !names.contains(t))
					continue;
				if(t == a.titleKey || t == a.artistKey)	// the song that gave its name to the album, unless another is named too
					title_song = title_song < 0? i : title_song;
				else
					return whichOf(a, tracks, i);
			}
			if(title_song >= 0)
				return title_song;
		}
		return -1;
	}

	/// Two songs of one name, "In the Flesh?" first and "In the Flesh" on the second disc: the numbers say which.
	int whichOf(const Album& a, const QStringList& tracks, int first) const
	{
		const int last = tracks.lastIndexOf(tracks[first]);
		if(last == first)
			return first;
		if(mNumbers.disc)
			return mNumbers.disc > 1? last : first;
		if(mNumbers.track)
			return mNumbers.track == first + 1? first : last;
		const bool asks = a.tracks[first].endsWith('?');
		return asks && !QFileInfo(mFile).completeBaseName().contains('?')? last : first;
	}

	static const QRegularExpression& number()
	{
		static const QRegularExpression rx("^(\\(?\\d{1,3}\\)?[ .,-]*)+(?=\\D)");
		return rx;
	}

	QString mFile;
	Numbers mNumbers;
	QString mAll;
	QSet<QString> mParts;
	QHash<QString,Keys> mKeys;	// by artist
};

/// The name of a file without its song nor its numbers: the same for all the songs of one copy of an album.
inline QString copyOf(const QString& file, const QString& song)
{
	static const QRegularExpression digits("\\d+"), discs("\\b(cd|disc|disk|disque)\\b"), article(" (the|a|an|le|la|les|un|une) / ");	// key() has none
	QString k = ' ' + loose(key(QFileInfo(file).completeBaseName())) + ' ';
	for(const QString& name: { song, withoutBrackets(song), shortName(song) })
	{
		const QString s = ' ' + loose(key(name)) + ' ';
		if(s.length() > 2 && k.lastIndexOf(s) >= 0)
		{
			k.replace(k.lastIndexOf(s), s.length(), " / ");
			k.replace(article, " / ");
			break;
		}
	}
	return k.remove(digits).remove(discs).simplified() + '.' + QFileInfo(file).suffix().toLower();
}

/// What the names of the files of one copy have in common, to show: "Pink floyd [The wall]".
inline QString sharedName(const QStringList& files)
{
	if(files.isEmpty())
		return QString();
	const QString first = QFileInfo(files.first()).completeBaseName(), last = QFileInfo(files.last()).completeBaseName(),
	    middle = QFileInfo(files[files.size() / 2]).completeBaseName();
	static const QRegularExpression ends("^[\\s\\d._)\\]-]+|([\\s._(\\[-]|\\b(cd|disc|disk)?[ ]?\\d{0,2}$)+$", QRegularExpression::CaseInsensitiveOption);
	QString best;
	for(int i = 0; i < first.length(); ++i)
	{
		for(int n = best.length() + 1; i + n <= first.length(); ++n)
		{
			const QString part = first.mid(i, n);
			if(!last.contains(part, Qt::CaseInsensitive) || !middle.contains(part, Qt::CaseInsensitive))
				break;
			best = part;
		}
		static const int CLEAR = 5;
		if(i == 0 && QString(best).remove(ends).length() >= CLEAR)
			break;	// what they begin with says more than what they end with
	}
	best.remove(ends);
	if(best.count('[') > best.count(']'))
		best += ']';
	if(best.count('(') > best.count(')'))
		best += ')';
	return best;
}

struct AlbumFile { QString id, name; quint64 size; int sources; Place place; };

/// The files that were made together: the songs of one rip, a whole album in one file, an archive.
struct Copy
{
	QString id, name;	// id: the same as long as it is the same copy
	bool archive = false;
	int disc = 0;	// one disc only, in one file
	std::map<int,QString> songs;	// by track; none for a whole album in one file
	QString file;	// the one file
	quint64 size = 0;
	int sources = 0;	// that have all of it
};

inline std::vector<Copy> copiesOf(const Album& album, const std::vector<AlbumFile>& files)
{
	struct Song { const AlbumFile *file; Numbers n; };
	std::map<QString,std::vector<Song>> groups;
	std::vector<Copy> copies;
	for(const AlbumFile& f: files)
	{
		if(f.place.whole)
		{
			Copy c;
			c.id = c.file = f.id;
			c.name = f.name;
			c.archive = isArchive(f.name);
			c.disc = numbersOf(f.name).disc;
			c.size = f.size;
			c.sources = f.sources;
			copies.push_back(c);
		}
		else if(f.place.track >= 0 && f.place.track < album.tracks.size())
			groups[copyOf(f.name, album.tracks[f.place.track])].push_back({ &f, numbersOf(f.name) });
	}

	static const int FEW = 3;	// songs: less is no copy of the album
	for(auto& g: groups)
		for(int nth = 1; ; ++nth)	// two rips may have the same kind of names
		{
			// The numbers of the songs follow the album, each disc from its own first song. One that does not is of another
			// record, "06. Comfortably Numb - Pink Floyd" of a compilation.
			std::map<std::pair<int,int>,std::set<int>> shifts;
			auto shiftOf = [](const Song& s) { return std::make_pair(s.n.disc, s.file->place.track + 1 - s.n.track); };
			for(const Song& s: g.second)
				if(s.n.track)
					shifts[shiftOf(s)].insert(s.file->place.track);
			auto follow = [&](const Song& s) { return s.n.track? shifts[shiftOf(s)].size() : size_t(0); };	// how many songs with this numbering

			std::map<int,Song> songs;
			for(const Song& s: g.second)
			{
				if(s.n.track && !s.file->place.stated && s.file->place.track + 1 != s.n.track && follow(s) < size_t(FEW))
					continue;
				const auto known = songs.find(s.file->place.track);
				if(known == songs.end())
					songs.insert({ s.file->place.track, s });
				else if(std::make_tuple(follow(s), s.file->sources, s.file->size) > std::make_tuple(follow(known->second), known->second.file->sources, known->second.file->size))
					known->second = s;
			}
			// A few songs whose names do not say the album: loose ones, or those of another album.
			const bool stated = std::any_of(songs.begin(), songs.end(), [](const std::pair<const int,Song>& i) { return i.second.file->place.stated; });
			if(songs.size() < size_t(FEW) || (!stated && int(songs.size()) * 2 < album.tracks.size()))
				break;
			Copy c;
			c.id = g.first + (nth > 1? '#' + QString::number(nth) : QString());
			QStringList names;
			QSet<QString> taken;
			for(const auto& s: songs)
			{
				const AlbumFile& f = *s.second.file;
				c.songs[s.first] = f.id;
				c.size += f.size;
				c.sources = c.sources? std::min(c.sources, f.sources) : f.sources;
				names << f.name;
				taken.insert(f.id);
			}
			c.name = sharedName(names);
			copies.push_back(c);
			g.second.erase(std::remove_if(g.second.begin(), g.second.end(), [&taken](const Song& s) { return taken.contains(s.file->id); }), g.second.end());
		}

	// The complete ones first, then those in one file, then the others. A studio master is ten times larger for the same music.
	auto rank = [&album](const Copy& c)
	{
		static const quint64 HUGE_SONG = 60ull * 1000 * 1000;
		const int songs = int(c.songs.size()), all = album.tracks.size();
		const bool huge = songs && c.size / songs > HUGE_SONG;
		const int group = !songs? (c.disc? 2 : 1) : songs * 10 >= all * 9? 0 : 3;
		return std::make_tuple(group, group == 3? -songs : 0, huge, -c.sources, -qint64(c.size));
	};
	std::stable_sort(copies.begin(), copies.end(), [&rank](const Copy& a, const Copy& b) { return rank(a) < rank(b); });
	return copies;
}

/// The album and the song that the name of a file says by its form, for the albums Wikipedia does not have:
/// "Artist - Album - 04 - Song", "Artist [Album] 04 - Song", "Artist_Album_04_Song", "01 04 Album - Song".
struct Said { QString artist, album, song; int number = 0; };
inline bool said(const QString& file, Said& s)
{
	static const QRegularExpression cut("\\s+-\\s+|[\\[\\]]|_"), number("^\\(?(?:\\d{1,2}[-. ])?(\\d{1,3})\\)?[.]?$"),
	    discs("^\\d{1,2} (\\d{1,3}) (.+?) - (.+)$"), year("^(19|20)\\d{2}$");
	const QString name = QFileInfo(file).completeBaseName();
	const QRegularExpressionMatch d = discs.match(name);
	if(d.hasMatch())
	{
		s = { QString(), d.captured(2).trimmed(), d.captured(3).trimmed(), d.captured(1).toInt() };
		return true;
	}
	QStringList parts;
	for(const QString& p: name.split(cut))
		if(!p.trimmed().isEmpty() && p.trimmed() != "-")
			parts << p.trimmed();
	for(int i = 2; i + 1 < parts.size(); ++i)
	{
		const QRegularExpressionMatch m = number.match(parts[i]);
		if(!m.hasMatch() || year.match(parts[i]).hasMatch())
			continue;
		QString album = parts[i-1];
		if(year.match(album).hasMatch() && i >= 3)
			album = parts[i-2];
		if(album.contains(QRegularExpression("^\\d*$")))
			return false;
		s = { parts[0], album, QStringList(parts.mid(i + 1)).join(" - "), m.captured(1).toInt() };
		return true;
	}
	return false;
}

/// Text of a wiki page without its markup.
inline QString plain(QString t)
{
	static const QRegularExpression refs("<ref[^>]*/>|<ref.*?</ref>|<!--.*?-->|<[^>]+>", QRegularExpression::DotMatchesEverythingOption),
	    link("\\[\\[(?:[^\\]|]*\\|)?([^\\]]*)\\]\\]"), with("\\{\\{[^{}]*?\\|([^{}|]*)\\}\\}"), bare("\\{\\{[^{}]*\\}\\}");
	t.remove(refs).replace(link, "\\1").replace(with, "\\1").remove(bare).remove("'''").remove("''").replace("&nbsp;", " ").replace("&amp;", "&");
	t = t.trimmed();
	static const QRegularExpression quotes(QString::fromUtf8("^[\\s\"“”«»]+|[\\s\"“”«»]+$"));
	t.remove(quotes);
	return t.count(QChar(0xAB)) > t.count(QChar(0xBB))? t + ' ' + QChar(0xBB) : t;	// the quotes of its last words
}

inline QString infobox(const QString& page, const QString& names)
{
	const QRegularExpression rx("^\\s*\\|\\s*(?:" + names + ")\\s*=[ \\t]*([^\\n]*)$", QRegularExpression::CaseInsensitiveOption | QRegularExpression::MultilineOption);
	const QRegularExpressionMatch m = rx.match(page);
	return m.hasMatch()? plain(m.captured(1)) : QString();
}

/// The songs of an album in their order. The lists of bonus songs, demos and later editions are left out.
inline QStringList tracksOf(const QString& page)
{
	const auto nocase = QRegularExpression::CaseInsensitiveOption | QRegularExpression::UseUnicodePropertiesOption;
	static const QRegularExpression list("\\{\\{\\s*(track ?list(ing)?|tracklist|pistes)\\s*(?=[|\\n])", nocase),
	    title("^(?:title|titre|piste)\\s*(\\d+)\\s*=(.*)$", nocase | QRegularExpression::DotMatchesEverythingOption),
	    heading("^=+\\s*(.*?)\\s*=+\\s*$", QRegularExpression::MultilineOption),
	    headline("\\|\\s*(?:headline|titre)\\s*=\\s*([^\\n|]*)", nocase),
	    later("bonus|deluxe|reissue|re-issue|r[ée]{1,2}dition|remaster|anniversar|expanded|edition|[ée]dition|demo|d[ée]mo|outtake|session|immersion|japan", nocase),
	    songs("^=+\\s*(track ?list|titres|liste des|pistes|chansons|morceaux|contenu|songs)[^=]*=+\\s*$", nocase | QRegularExpression::MultilineOption),
	    row("^[#*]+\\s*(.*)$", QRegularExpression::MultilineOption), quoted(QString::fromUtf8("[\"“«]\\s*(.+?)\\s*[\"”»]"));

	QStringList out;
	QSet<QString> known;
	QSet<int> numbers;
	auto add = [&out,&known,&numbers](const QString& t, int number = 0)
	{
		// Twice the same name is another list of the same songs, unless its number is new: "In the Flesh?" 1, "In the Flesh" 21.
		const bool new_number = number && !numbers.contains(number);
		if(!t.isEmpty() && t.length() < 150 && (!known.contains(key(t)) || new_number))
		{
			known.insert(key(t));
			numbers.insert(number);
			out << t;
		}
	};

	QRegularExpressionMatchIterator it = list.globalMatch(page);
	while(it.hasNext())
	{
		const QRegularExpressionMatch m = it.next();
		// The template to its closing braces, cut at the bars that are its own.
		QStringList fields;
		QString field;
		int braces = 1, links = 0;
		for(int i = m.capturedEnd(); i < page.length() && braces > 0; ++i)
		{
			const QString two = page.mid(i, 2);
			if(two == "{{" || two == "}}" || two == "[[" || two == "]]")
			{
				braces += two == "{{"? 1 : two == "}}"? -1 : 0;
				links += two == "[["? 1 : two == "]]"? -1 : 0;
				field += two;
				++i;
			}
			else if(page[i] == '|' && braces == 1 && links <= 0)
			{
				fields << field;
				field.clear();
			}
			else
				field += page[i];
		}
		if(braces == 0)
			field.chop(2);
		fields << field;

		QString named;	// the heading above and the one of the list
		QRegularExpressionMatchIterator h = heading.globalMatch(page.left(m.capturedStart()));
		while(h.hasNext())
			named = h.next().captured(1);
		const QRegularExpressionMatch own = headline.match('|' + fields.join('|'));
		named += ' ' + (own.hasMatch()? own.captured(1) : QString());
		if(!out.isEmpty() && later.match(named).hasMatch())
			continue;
		for(const QString& f: fields)
		{
			const QRegularExpressionMatch t = title.match(f.trimmed());
			if(t.hasMatch())
				add(plain(t.captured(2)), t.captured(1).toInt());
		}
	}
	if(!out.isEmpty())
		return out;

	const QRegularExpressionMatch s = songs.match(page);
	if(!s.hasMatch())
		return out;
	QString section = page.mid(s.capturedEnd());
	const int end = section.indexOf(QRegularExpression("^==[^=]", QRegularExpression::MultilineOption));
	if(end >= 0)
		section.truncate(end);
	QRegularExpressionMatchIterator r = row.globalMatch(section);
	while(r.hasNext())
	{
		const QString line = plain(r.next().captured(1));
		const QRegularExpressionMatch q = quoted.match(line);
		static const QRegularExpression after(QString::fromUtf8("\\s+[–—-]\\s+|\\s*\\(\\d|\\s*:\\s*\\d|\\s+\\d+:\\d\\d"));
		add(q.hasMatch()? q.captured(1) : line.section(after, 0, 0).trimmed());
	}
	return out;
}

}
