# Phones among your friends

A friend can run RetroShare on a phone, with the RetroShare app. A phone has
a small battery and often a costly data plan, so recent versions of
RetroShare are **phone-friendly**: your node spares the phones among its
friends and acts as their **home**. A recent node does it on its own; the
box **Serve the phones of my friends** of the Network page of the
[Preferences](settings-network.md) turns it off.

## What your node does for a phone

While the app of the phone runs in the background, your node:

- sends the phone no file search, and only the tunnel requests meant for the
  phone's own identities;
- keeps the lines of the chat rooms and gives them to the phone when its user
  opens the app again. The first line of a room after five minutes of
  silence, and a line that names the phone's user, go at once: the phone
  shows them as a notification;
- answers the short sign of life that the phone sends every few minutes.

The phone can then sleep between two signs of life, which saves its battery
and its data.

The lines your node keeps are held in memory: if your node restarts, they are
lost, and the phone asks its other friends for the history of the rooms.

## Nodes that are not homes

An older version of RetroShare is not phone-friendly. Such a node sends a
phone everything at once, which keeps waking the phone up, drains its battery
and uses its data. While the phone sleeps, the link with that node drops, so
its messages may only reach the phone when its user opens the app. The app
shows a battery icon beside such nodes.

## How to

1. Help a friend who uses a phone: add each other as friends as usual, see
   [Adding friends](start-friends.md). Nothing else is needed.
2. Be a good home: keep your node running and up to date. The phone counts
   on it while its app is in the background.
