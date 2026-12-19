# Node

The Node page of the [Preferences](settings.md) shows the identifiers of your
node and of your profile, and lets you export your profile and your friends
list. Nothing on this page is a setting: it is information and three buttons.

Your RetroShare ID, the text you give to a friend, is on the
[Home](home.md) page.

## Layout

The page is split into three blocks.

**Public Information**

- **Name:** the name of your profile.
- **Location:** the name of this node.
- **Location ID:** the identifier of this node. Each node of a profile has
  its own.
- **Software Version:** shown as **RetroShare version:** and **libretroshare
  version:**, the version of the program and of its core library.
- **Online since:** the date and time RetroShare was started.

**Profile**

- **PGP Id:** the identifier of your profile key.
- **PGP fingerprint:** the fingerprint of your profile key. Compare it with a
  friend over another channel to check that a profile really is yours.
- **Friend nodes:** the number of profiles you have accepted as friends.
- **Export Profile:** the **Export profile** button.
- **Export Friendslist:** the **Export friends list** button.
- **RetroShare 0.6.7:** shown only when the key of your profile is one that
  RetroShare 0.6.7 and older cannot read, or one you changed for them. See
  "Let a friend who uses RetroShare 0.6.7 add you" below.

**Other Information**

- **Profile path:** the directory where the data of this node is stored.
- **Statistics:** the **Show statistics** button.

## Buttons

- **Export profile**: saves your profile key pair to an `.asc` file. The file
  is encrypted: you need the password of your profile to use it. Import it on
  another computer to create a new node for the same profile; the friends you
  add on the new node recognise it as yours. RetroShare confirms with
  **Your identity was successfully saved**, or reports that an error
  occurred.
- **Export friends list**: saves the list of your friends and of their groups
  to an `.xml` file that you can import on another node. RetroShare reminds
  you that this file is not encrypted.
- **Show statistics**: opens the [Statistics](statistics.md) window.
- **Make readable by RetroShare 0.6.7**: signs the key of your profile again
  in the way RetroShare 0.6.7 and older read. RetroShare explains what it
  does, asks for the password of your profile, copies your key files, then
  changes the signature. The key itself, its **PGP Id**, its **PGP
  fingerprint**, your profile and your friends stay the same.
- **Put the original signature back**: shown in place of the button above
  once the key was changed. It gives the key the signature it had when your
  profile was created. No password is asked.

## How to

### Use your profile on a second computer

1. Click **Export profile** and choose where to save the `.asc` file.
2. Copy the file to the other computer.
3. On the other computer, start RetroShare and import the file when you
   create the profile. See [Profiles and nodes](start-profile.md).
4. Optionally, click **Export friends list** here and import the `.xml` file
   on the new node to get the same friends.

### Let a friend who uses RetroShare 0.6.7 add you

RetroShare 0.6.7, 0.6.7.1, 0.6.7.2 and 0.6.7.3 cannot read the key of a
profile created with a version of RetroShare made since the end of 2024. Your
profile is sound: it is their version that is too old. What your friend sees
or tells you is one of these:

- the red mark of the Connect Friend Wizard, with the text
  **Not a valid Retroshare certificate!**;
- **Certificate Load Failed: Unknown certificate error**;
- **Could not read key. Format error?** in their log;
- "corrupt cert", "corrupted certificate" or "invalid certificate" in a chat.

Either your friend updates RetroShare, or you make your key readable for
them:

1. Open the [Preferences](settings.md), page **Node**. The line
   **RetroShare 0.6.7:** says that friends who use RetroShare 0.6.7 or older
   cannot add this profile. If there is no such line, your key is not
   concerned: the cause is elsewhere.
2. Click **Make readable by RetroShare 0.6.7** and answer **Yes**.
3. Type the password of your profile.
4. Give your RetroShare ID or your certificate again to the friends who could
   not add you: the one they have is the old one. Your other friends have
   nothing to do.

Your key files are copied before the change, beside the originals, with
names ending in `.before-0.6.7-option`. If you run several nodes with this
profile, do the same on each of them.

### Go back to the original signature

1. Open the [Preferences](settings.md), page **Node**.
2. Click **Put the original signature back** and answer **Yes**.

RetroShare 0.6.7 and older will again refuse your certificate. The friends
you already have, on any version, are not affected by either change.

## See also

- [Home](home.md)
- [Profiles and nodes](start-profile.md)
- [Network](settings-network.md)
