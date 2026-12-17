/*******************************************************************************
 * gui/statistics/TurtleRouterDialog.h                                         *
 *                                                                             *
 * Copyright (c) 2011 Retroshare Team <retroshare.project@gmail.com>           *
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

#pragma once

#include <retroshare/rsturtle.h>
#include <retroshare/rstypes.h>

#include <retroshare-gui/RsAutoUpdatePage.h>

#include <QTreeWidgetItem>
#include <ctime>
#include <map>
#include <set>
#include "ui_TurtleRouterDialog.h"
#include "ui_TurtleRouterStatistics.h"

class QModelIndex;
class QPainter;
class FTTunnelsListDelegate ;

class TurtleTreeWidgetItem : public QTreeWidgetItem
{
public:
	using QTreeWidgetItem::QTreeWidgetItem;

	bool operator<(const QTreeWidgetItem &other) const override
	{
		QTreeWidget *tw = treeWidget();
		if (!tw) return false;

		int column = tw->sortColumn();

		if (!parent())
		{
			// Top level items are always sorted by text (or just stay where they are if they are headers)
			return QTreeWidgetItem::operator<(other);
		}

		// Check for numeric sorting in UserRole
		QVariant v1 = data(column, Qt::UserRole);
		QVariant v2 = other.data(column, Qt::UserRole);

		if (v1.isValid() && v2.isValid())
		{
			return v1.toDouble() < v2.toDouble();
		}

		// Specialized sorting for the "String" column in Requests tab
		// We want complex expressions to be last.
		if (column == 3 && tw->objectName() == "_f2f_TW")
		{
			QString s1 = text(column);
			QString s2 = other.text(column);

			auto isComplex = [](const QString& s) {
				return s.startsWith("(") || s.startsWith("NAME") || s.startsWith("SIZE") || 
				       s.startsWith("DATE") || s.startsWith("EXTENSION") || s.startsWith("PATH") || 
				       s.startsWith("HASH") || s.startsWith("POPULARITY") || s.startsWith("Generic search");
			};

			bool complex1 = isComplex(s1);
			bool complex2 = isComplex(s2);

			if (complex1 && !complex2) return false;
			if (!complex1 && complex2) return true;
		}

		return QTreeWidgetItem::operator<(other);
	}
};

class TurtleRouterDialog: public RsAutoUpdatePage, public Ui::TurtleRouterDialogForm
{
	Q_OBJECT

	public:
		TurtleRouterDialog(QWidget *parent = NULL) ;
		~TurtleRouterDialog();
		
		// Cache for peer names.
        static QString getPeerName(const RsPeerId &peer_id) ;

	private:
		void updateTunnelRequests(	const std::vector<std::vector<std::basic_string<char> > >&, 
											const std::vector<std::vector<std::basic_string<char> > >&, 
											const std::vector<TurtleSearchRequestDisplayInfo >&,
											const std::vector<TurtleTunnelRequestDisplayInfo >&) ;
											
		void processSettings(bool bLoad);
		bool m_bProcessSettings;

		virtual void updateDisplay() ;
		QTreeWidgetItem *findParentHashItem(const std::string& hash) ;

		// The name of a tunnel end: our own node by its name, as the core names friends.
		QString tunnelEndName(const std::string& end) ;

		// Shows the file of a tunnel hash on its row: its name when known, else the hash.
		void showFileOfHash(QTreeWidgetItem *item, const std::string& hash) ;

		// Looks up the files of the given tunnel hashes off the GUI thread.
		void lookUpFilesOfHashes(const std::set<std::string>& hashes) ;

		std::map<std::string,QTreeWidgetItem*> top_level_hashes ;
		QTreeWidgetItem *top_level_unknown_hashes ;
		QTreeWidgetItem *top_level_s_requests ;
		QTreeWidgetItem *top_level_t_requests ;

		// The file of a tunnel hash: a download, or a file we share for a tunnel we serve.
		// An empty name means that no download nor shared file has this hash.
		struct TunnelFile
		{
			QString name ;
			std::string file_hash ;
			time_t looked_up ;
		};

		std::map<std::string,TunnelFile> mTunnelFiles ;	// by tunnel hash
		bool mFileLookupRunning ;

		std::string mOwnId ;
		QString mOwnName ;

protected:
	void hideEvent(QHideEvent *event) override;
	FTTunnelsListDelegate *FTTDelegate;

} ;
