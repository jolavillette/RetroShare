Patches applied to combo-ncs after every branch is merged (local/tools/dbear/ncs-combo.sh).

ncs/adapt is cut from NewCmakeStack: it can only edit files as that branch has them. A file that
comes from our combo branches (the Windows deploy script, edited by several of them) is adapted
here instead, by a patch against the merged tree. A patch that no longer applies stops the script.

- deploy-windows-refactored-tree.patch: build_scripts/Windows-msys2/deploy-windows.sh takes the
  plugins from <build>/lib/retroshare/extensions6 and the data files (qss, stylesheets, sounds,
  bdboot.txt, web UI) from a scratch `cmake --install`, since the refactored tree keeps them
  under retroshare-gui/data. The portable archive and the installer keep their layout.
- installer-splash-moved.patch: retroshare.nsi takes the splash image from
  retroshare-gui/data/images/logo, where the refactor moved it.
