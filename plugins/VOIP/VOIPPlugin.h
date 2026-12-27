/*******************************************************************************
 * plugins/VOIP/VOIPPlugin.h                                                   *
 *                                                                             *
 * Copyright 2015 by retroshare team <retroshare.project@gmail.com>            *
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

/*VOIP*/
#include "gui/VOIPToasterNotify.h"

/*libretroshare"*/
#include <retroshare/rsplugin.h>
#include <retroshare/rsevents.h>
#include <rsitems/rsserviceids.h>

class VOIPGUIHandler ;
class VOIPNotify ;

class VOIPPlugin: public RsPlugin
{
	public:
		VOIPPlugin() ;
		virtual ~VOIPPlugin() ;

		// The VOIP service and its settings (voip.cfg) belong to libretroshare
		// (rsVoip, option RS_VOIP): the plugin is its desktop front end.
		virtual p3Service      *p3_service() 			const	{ return NULL; }
		virtual p3Config       *p3_config()             const { return NULL; }
		virtual uint16_t        rs_service_id()         const { return static_cast<uint16_t>(RsServiceType::VOIP) ; }
		virtual ConfigPage     *qt_config_page()        const ;
		virtual QDialog        *qt_about_page()         const ;
		virtual ChatWidgetHolder *qt_get_chat_widget_holder(ChatWidget *chatWidget) const ;
		
		virtual QIcon *qt_icon() const;
		virtual std::string    qt_stylesheet() { return "VOIP"; }
		virtual QTranslator    *qt_translator(QApplication *app, const QString& languageCode, const QString& externalDir) const;
		virtual void           qt_sound_events(SoundEvents &events) const;

		virtual void getPluginVersion(int& major, int& minor, int &build, int& svn_rev) const ;
		virtual void setPlugInHandler(RsPluginHandler *pgHandler);

		// No config file of its own: voip.cfg is saved by libretroshare.
		virtual std::string configurationFileName() const { return std::string() ; }

		virtual std::string getShortPluginDescription() const ;
		virtual std::string getPluginName() const;
		virtual void getLibraries(std::list<RsLibraryInfo> &libraries);
		virtual void setInterfaces(RsPlugInInterfaces& interfaces);

		//================================== RsPlugin Notify ==================================//
		virtual ToasterNotify *qt_toasterNotify();

	private:
		void handleVoipEvent(std::shared_ptr<const RsEvent> event) ;

		mutable RsPluginHandler *mPlugInHandler;
		mutable RsPeers* mPeers;
		mutable ConfigPage *config_page ;
		RsEventsHandlerId_t mEventHandlerId ;
		mutable QIcon *mIcon;

		VOIPNotify *mVOIPNotify ;
		VOIPGUIHandler *mVOIPGUIHandler ;
		VOIPToasterNotify *mVOIPToasterNotify ;
};

