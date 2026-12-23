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
	QStringList trackKeys, plainTrackKeys, shortTrackKeys;	// plain: without what is in brackets; short: without a second name
	void prepare();

	bool studio() const { return kind.contains("studio", Qt::CaseInsensitive); }
};

inline bool isAudio(const QString& file)
{
	static const QSet<QString> audio = { "mp3", "flac", "ogg", "oga", "m4a", "m4b", "aac", "wav", "wma", "opus", "ape", "alac", "aiff", "mka" };
	return audio.contains(QFileInfo(file).suffix().toLower());
}

inline bool isLossless(const QString& file)
{
	static const QSet<QString> lossless = { "flac", "wav", "ape", "alac", "aiff" };
	return lossless.contains(QFileInfo(file).suffix().toLower());
}

/// Too large for one song: the album in one file.
inline bool isWholeAlbum(const QString& file, quint64 size)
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
	for(const QString& t: tracks)
	{
		trackKeys << key(t);
		plainTrackKeys << key(withoutBrackets(t));
		shortTrackKeys << key(shortName(t));
	}
}

struct Place { bool stated = false; int track = -1; };	// stated: the name of the file says this album

/// The song of the album a file is; -1 when it is none of them.
class FileName
{
public:
	/// What the name may say, part by part: "Pink floyd [The wall] 1-10 - One of my turns.flac" gives "pink floyd", "wall",
	/// "one of my turns".
	explicit FileName(const QString& file = QString()): mAll(' ' + key(QFileInfo(file).completeBaseName()) + ' ')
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

	Place placeIn(const Album& a)
	{
		Place place;
		auto known = mKeys.constFind(a.artistKey);
		if(known == mKeys.constEnd())
		{
			QSet<QString> keys = mParts;	// with and without the artist in front
			if(!a.artistKey.isEmpty())
				for(const QString& part: mParts)
					if(part.startsWith(a.artistKey + ' '))
					{
						QString rest = part.mid(a.artistKey.length() + 1);
						keys.insert(key(rest));
						keys.insert(key(rest.remove(number())));
					}
			known = mKeys.insert(a.artistKey, keys);
		}
		const QSet<QString>& keys = known.value();

		// An album named after its artist: that name in a file says the artist only.
		place.stated = a.titleKey != a.artistKey && keys.contains(a.titleKey);
		if(!place.stated && (a.artistKey.isEmpty() || !mAll.contains(' ' + a.artistKey + ' ')))
			return place;

		for(const QStringList& tracks: { a.trackKeys, a.plainTrackKeys, a.shortTrackKeys })	// "Time (live)" is "Time" when no song has its whole name
		{
			int title_song = -1;
			for(int i = 0; i < tracks.size(); ++i)
			{
				const QString& t = tracks[i];
				if(t.isEmpty() || !keys.contains(t))
					continue;
				if(t == a.titleKey || t == a.artistKey)	// the song that gave its name to the album, unless another is named too
					title_song = title_song < 0? i : title_song;
				else
				{
					place.track = i;
					return place;
				}
			}
			if(title_song >= 0)
			{
				place.track = title_song;
				return place;
			}
		}
		return place;
	}

private:
	static const QRegularExpression& number()
	{
		static const QRegularExpression rx("^(\\(?\\d{1,3}\\)?[ .,-]*)+(?=\\D)");
		return rx;
	}

	QString mAll;
	QSet<QString> mParts;
	QHash<QString,QSet<QString>> mKeys;	// by artist
};

/// The name of a file without its song nor its numbers: the same for all the songs of one copy of an album.
inline QString copyOf(const QString& file, const QString& song)
{
	static const QRegularExpression digits("\\d+");
	QString k = ' ' + key(QFileInfo(file).completeBaseName()) + ' ';
	for(const QString& s: { key(song), key(withoutBrackets(song)), key(shortName(song)) })
		if(!s.isEmpty() && k.lastIndexOf(' ' + s + ' ') >= 0)
		{
			k.replace(k.lastIndexOf(' ' + s + ' '), s.length() + 2, "  ");
			break;
		}
	return k.remove(digits).simplified() + '.' + QFileInfo(file).suffix().toLower();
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
	auto add = [&out,&known](const QString& t)
	{
		if(!t.isEmpty() && t.length() < 150 && !known.contains(key(t)))
		{
			known.insert(key(t));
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
				add(plain(t.captured(2)));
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
