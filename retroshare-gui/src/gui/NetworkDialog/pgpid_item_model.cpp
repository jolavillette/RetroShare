/*******************************************************************************
 * retroshare-gui/src/gui/NetworkDialog/pgpid_item_model.cpp                   *
 *                                                                             *
 * Copyright (C) 2018 by Retroshare Team     <retroshare.project@gmail.com>    *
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

#include "pgpid_item_model.h"
#include <time.h>
#include <retroshare/rspeers.h>
#include <QIcon>
#include <QBrush>

#define IMAGE_AUTHED         ":/images/accepted16.png"
#define IMAGE_DENIED         ":/images/denied16.png"
#define IMAGE_TRUSTED        ":/images/rs-2.png"

/*TODO:
 * using list here for internal data storage is not best option
*/
pgpid_item_model::pgpid_item_model(float &_font_height,  QObject *parent)
    : QAbstractTableModel(parent), font_height(_font_height)
{
}

QVariant pgpid_item_model::headerData(int section, Qt::Orientation orientation, int role) const
{
    if(orientation == Qt::Horizontal)
    {
        if(role == Qt::ToolTipRole)
        {
            switch(section)
            {
            case PGP_ITEM_MODEL_COLUMN_CHECK:
                return QString(tr(" Do you accept connections signed by this profile?"));
                break;
            case PGP_ITEM_MODEL_COLUMN_PEERNAME:
                return QString(tr("Name of the profile"));
                break;
            case PGP_ITEM_MODEL_COLUMN_I_AUTH_PEER:
                return QString(tr("The trust level you gave, and whether you signed this key"));
                break;
            case PGP_ITEM_MODEL_COLUMN_PEER_AUTH_ME:
                return QString(tr("Whether this person signed your key"));
                break;
            case PGP_ITEM_MODEL_COLUMN_PEERID:
                return QString(tr("ID of the key of this profile"));
                break;
            case PGP_ITEM_MODEL_COLUMN_LAST_USED:
                return QString(tr("Last time this key was received or used for a connection"));
                break;
            }
        }
        else if(role == Qt::DisplayRole)
        {
            switch(section)
            {
            case PGP_ITEM_MODEL_COLUMN_CHECK:
                return QString(tr("Connections"));
                break;
            case PGP_ITEM_MODEL_COLUMN_PEERNAME:
                return QString(tr("Profile"));
                break;
            case PGP_ITEM_MODEL_COLUMN_I_AUTH_PEER:
                return QString(tr("Trust level"));
                break;
            case PGP_ITEM_MODEL_COLUMN_PEER_AUTH_ME:
                return QString(tr("Has signed your key?"));
                break;
            case PGP_ITEM_MODEL_COLUMN_PEERID:
                return QString(tr("Id"));
                break;
            case PGP_ITEM_MODEL_COLUMN_LAST_USED:
                return QString(tr("Last used"));
                break;
            }
        }
        else if (role == Qt::TextAlignmentRole)
        {
            switch(section)
            {
            default:
                return (uint32_t)(Qt::AlignHCenter | Qt::AlignVCenter);
                break;
            }
        }
        else if(role == Qt::SizeHintRole)
        {
            switch(section)
            {
            case PGP_ITEM_MODEL_COLUMN_CHECK:
                return 25*font_height;
                break;
            case PGP_ITEM_MODEL_COLUMN_PEERNAME: case PGP_ITEM_MODEL_COLUMN_I_AUTH_PEER: case PGP_ITEM_MODEL_COLUMN_PEER_AUTH_ME:
                return 200*font_height;
                break;
            case PGP_ITEM_MODEL_COLUMN_LAST_USED:
                return 75*font_height;
                break;
            }

        }
    }
    return QVariant();
}


bool pgpid_item_model::getDetails(int row, RsPeerDetails& detail) const
{
    if((unsigned)row >= neighs.size())
        return false;

    if(mCachedRow != row)
    {
        if (!rsPeers->getGPGDetails(neighs[row], mCachedDetails))
        {
            mCachedRow = -1;
            return false;
        }
        mCachedRow = row;
    }

    detail = mCachedDetails;
    return true;
}

int pgpid_item_model::rowCount(const QModelIndex &/*parent*/) const
{
    return neighs.size();
}

int pgpid_item_model::columnCount(const QModelIndex &/*parent*/) const
{
    return PGP_ITEM_MODEL_COLUMN_COUNT;
}


QVariant pgpid_item_model::data(const QModelIndex &index, int role) const
{
    if (!index.isValid())
        return QVariant();

    RsPeerDetails detail;
    if (!getDetails(index.row(), detail))
        return QVariant();
    if(role == Qt::EditRole) //some columns return raw data for editrole, used for proper filtering and sorting
    {
        switch(index.column())
        {
        case PGP_ITEM_MODEL_COLUMN_LAST_USED:
            return detail.lastUsed;
            break;
        case PGP_ITEM_MODEL_COLUMN_I_AUTH_PEER:
        {
            if (detail.ownsign)
                return RS_TRUST_LVL_ULTIMATE;
            return detail.trustLvl;
        }
            break;
        case PGP_ITEM_MODEL_COLUMN_PEER_AUTH_ME:
            return detail.hasSignedMe;
            break;
        case PGP_ITEM_MODEL_COLUMN_CHECK:
            return detail.accept_connection;
            break;
        default:
            break;
        }

    }
    //we using editrole only where it is useful, for other data we use display, so no "else if" here
    if(role == Qt::DisplayRole || role == Qt::EditRole)
    {
        switch(index.column())
        {
        case PGP_ITEM_MODEL_COLUMN_PEERNAME:
            return QString::fromUtf8(detail.name.c_str());
            break;
        case PGP_ITEM_MODEL_COLUMN_PEERID:
            return QString::fromStdString(detail.gpg_id.toStdString());
            break;
        case PGP_ITEM_MODEL_COLUMN_I_AUTH_PEER:
        {
            if (detail.ownsign)
                return tr("Personal signature");
            else
            {
                switch(detail.trustLvl)
                {
                    case RS_TRUST_LVL_MARGINAL: return tr("Partially trusted") ; break;
                    case RS_TRUST_LVL_FULL:
                    case RS_TRUST_LVL_ULTIMATE: return tr("Fully trusted peer") ; break ;
                    case RS_TRUST_LVL_NEVER:    return tr("Untrusted peer") ; break ;
                    case RS_TRUST_LVL_UNKNOWN:  return tr("Unknown trust") ; break ;
                    case RS_TRUST_LVL_UNDEFINED:
                    default: 							return tr("Trust not set") ; break ;
                }
            }
        }
            break;
        case PGP_ITEM_MODEL_COLUMN_PEER_AUTH_ME:
        {
            if (detail.hasSignedMe)
                return tr("Yes");
            else
                return tr("No");
        }
            break;
        case PGP_ITEM_MODEL_COLUMN_LAST_USED:
        {
            time_t now = time(NULL);
            uint64_t last_time_used = now - detail.lastUsed ;
            QString lst_used_str ;

            if(last_time_used < 3600)
                lst_used_str = tr("Last hour") ;
            else if(last_time_used < 86400)
                lst_used_str = tr("Today") ;
            else if(last_time_used > 86400 * 15000)
                lst_used_str = tr("Never");
            else
                lst_used_str = tr("%1 days ago").arg((int)( last_time_used / 86400 )) ;


            return lst_used_str;
        }
            break;
        case PGP_ITEM_MODEL_COLUMN_CHECK:
        {
            if (detail.accept_connection || rsPeers->getGPGOwnId() == detail.gpg_id)
                return tr("Accepted");
			else
                return tr("Denied");
        }
            break;


        }
    }
    else if(role == Qt::ToolTipRole)
    {
        switch(index.column())
        {
        case PGP_ITEM_MODEL_COLUMN_I_AUTH_PEER:
        {
            if (detail.ownsign)
                return tr("PGP key signed by you");
        }
            break;
        default:
        {
            if (!detail.accept_connection && detail.hasSignedMe)
            {
                return QString::fromUtf8(detail.name.c_str()) + tr(" has authenticated you. \nRight-click and select 'make friend' to be able to connect.");
            }
        }
            break;

        }
    }
    else if(role == Qt::DecorationRole)
    {
        switch(index.column())
        {
        case PGP_ITEM_MODEL_COLUMN_CHECK:
        {
            if (detail.accept_connection)
                return QIcon(IMAGE_AUTHED);
            else
                return QIcon(IMAGE_DENIED);

        }
            break;
        }
    }
    else if(role == Qt::BackgroundRole)
    {
        if (detail.accept_connection)
        {
            if (detail.ownsign)
            {
                return QBrush(mBackgroundColorOwnSign);
            }
            else
            {
                return QBrush(mBackgroundColorAcceptConnection);
            }
        }
        else
        {
            if (detail.hasSignedMe)
            {
                return QBrush(mBackgroundColorHasSignedMe);
            }
            else
            {
                return QBrush(mBackgroundColorDenied);
            }
        }
    }
    else if(role == Qt::ForegroundRole)
    {
        return QBrush(mTextColor);
    }
    return QVariant();
}


void pgpid_item_model::data_updated(std::list<RsPgpId> &new_neighs)
{
    // Rows are kept sorted by key id, without duplicates

    new_neighs.sort();
    new_neighs.unique();

    if(neighs.empty())
    {
        beginResetModel();
        neighs.assign(new_neighs.begin(), new_neighs.end());
        mCachedRow = -1;
        endResetModel();
        return;
    }

    // Each key added or removed is announced at its own row. The view sorts the rows with a
    // proxy, which keeps its order only if the other rows still hold the same key afterwards.

    size_t row = 0;
    auto it = new_neighs.begin();

    while(row < neighs.size() || it != new_neighs.end())
    {
        if(it == new_neighs.end() || (row < neighs.size() && neighs[row] < *it))
        {
            beginRemoveRows(QModelIndex(), row, row);
            neighs.erase(neighs.begin() + row);
            mCachedRow = -1;
            endRemoveRows();
        }
        else if(row == neighs.size() || *it < neighs[row])
        {
            beginInsertRows(QModelIndex(), row, row);
            neighs.insert(neighs.begin() + row, *it);
            mCachedRow = -1;
            endInsertRows();

            ++row;
            ++it;
        }
        else
        {
            ++row;
            ++it;
        }
    }

    // The details of the keys that stay may have changed

    mCachedRow = -1;
}

