/*******************************************************************************
 * util/RsNetUtil.cpp                                                          *
 *                                                                             *
 * Copyright (c) 2014 Retroshare Team <retroshare.project@gmail.com>           *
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

#include <QCoreApplication>
#include <QHostAddress>
#include <QPointer>
#include <QStringList>
#include <QTcpSocket>
#include <QTimer>

#include <memory>

#include "RsNetUtil.h"

#include <iostream>

#ifdef WINDOWS_SYS
#include <ws2tcpip.h>
#else
#include <netinet/in.h>
#endif

bool RsNetUtil::parseAddrFromQString(const QString& s, struct sockaddr_storage& addr, int& bytes)
{
	QStringList lst = s.split(".") ;
	bytes = 0 ;

	memset(&addr,0,sizeof(sockaddr_storage)) ;

	addr.ss_family = AF_INET ;

	// An IPv4 address has exactly four parts.
	if(lst.size() != 4)
		return false ;

	QStringList::const_iterator it = lst.begin();
	bool ok ;

	uint32_t s1 = (*it).toInt(&ok) ; ++it ; if(!ok) return false ; if(it ==lst.end()) return false ;
	uint32_t s2 = (*it).toInt(&ok) ; ++it ; if(!ok) return false ; if(it ==lst.end()) return false ;
	uint32_t s3 = (*it).toInt(&ok) ; ++it ; if(!ok) return false ; if(it ==lst.end()) return false ;

	QStringList lst2 = (*it).split("/") ;

	// The last part may be followed by one mask, nothing more.
	if(lst2.size() > 2)
		return false ;

	it = lst2.begin();

	uint32_t s4 ;
	s4 = (*it).toInt(&ok) ; ++it ; if(!ok) return false ;

	// Each part is one byte: a negative value wraps above 255 too.
	if(s1 > 255 || s2 > 255 || s3 > 255 || s4 > 255)
		return false ;

	if(it != lst2.end())
	{
		uint32_t x = (*it).toInt(&ok) ; if(!ok) return false ;
		if(x%8 != 0)
			return false ;

        if(x != 16 &&  x != 24 && x != 32)
			return false ;

		bytes = 4 - x/8 ;
	}

	const sockaddr_in *in = (const sockaddr_in*)&addr ;
	((uint8_t*)&in->sin_addr.s_addr)[0] = s1 ;
	((uint8_t*)&in->sin_addr.s_addr)[1] = s2 ;
	((uint8_t*)&in->sin_addr.s_addr)[2] = s3 ;
	((uint8_t*)&in->sin_addr.s_addr)[3] = s4 ;

	return true;
}

QString RsNetUtil::printAddr(const struct sockaddr_storage& addr)
{
	const sockaddr_in *in = (const sockaddr_in*)&addr ;

	uint8_t *bytes = (uint8_t *) &(in->sin_addr.s_addr);
	return QString("%1.%2.%3.%4").arg(bytes[0]).arg(bytes[1]).arg(bytes[2]).arg(bytes[3]);
}

QString RsNetUtil::printAddrRange(const struct sockaddr_storage& addr, uint8_t masked_bytes)
{
	const sockaddr_in *in = (const sockaddr_in*)&addr ;

	uint8_t *bytes = (uint8_t *) &(in->sin_addr.s_addr);

	switch(masked_bytes)
	{
	case 0:
		return QString("%1.%2.%3.%4").arg(bytes[0]).arg(bytes[1]).arg(bytes[2]).arg(bytes[3]);
	case 1:
		return QString("%1.%2.%3.255/24").arg(bytes[0]).arg(bytes[1]).arg(bytes[2]);
	case 2:
		return QString("%1.%2.255.255/16").arg(bytes[0]).arg(bytes[1]);
	}

	std::cerr << "ERROR: Wrong format : masked_bytes = " << masked_bytes << std::endl;
	return QCoreApplication::translate("RsNetUtil", "Invalid format");
}

void RsNetUtil::checkTcpServer(const QString& host, quint16 port, int msecs, QObject *context,
                               const std::function<void(bool answers)>& answered)
{
	/* The socket is not a child of context: destroyed with it, it would report
	 * its end to a context half destroyed. It deletes itself once answered. */
	QTcpSocket *socket = new QTcpSocket;
	QTimer *timer = new QTimer(socket);
	timer->setSingleShot(true);

	QPointer<QObject> guard(context);
	std::shared_ptr<bool> done = std::make_shared<bool>(false);

	auto finish = [socket, timer, guard, done, answered](bool answers)
	{
		if(*done)	// the socket ends with more than one signal
			return;

		*done = true;
		timer->stop();
		socket->deleteLater();

		if(guard)
			answered(answers);
	};

	/* A connection counts only with a peer address: Qt on macOS reports a
	 * connection to a local port nothing listens on as made, without a peer. */
	QObject::connect(socket, &QTcpSocket::connected, socket, [socket, finish]()
	{
		finish(!socket->peerAddress().isNull());
	});

	/* Refused, unreachable or no such host: the socket is unconnected again. */
	QObject::connect(socket, &QAbstractSocket::stateChanged, socket, [finish](QAbstractSocket::SocketState state)
	{
		if(state == QAbstractSocket::UnconnectedState)
			finish(false);
	});

	QObject::connect(timer, &QTimer::timeout, socket, [finish]() { finish(false); });

	timer->start(msecs);
	socket->connectToHost(host, port);
}
