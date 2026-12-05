#!/bin/bash

# After every Git commit affecting web...
# Use './web_update.sh all' to update also presentation and scripts and data

echo "Syncing 'rcourse' directory"
echo
chmod 644 rcourse/*
chmod 711 rcourse
rsync -arv --exclude=*~ --progress rcourse striga:~/soubory.trapa.cz/htdocs/ || { echo "Error!" && exit 1; }
echo

# Copy also presentation and scripts and data
if [ "$1" == "all" ]; then
	# Copy presentation
	echo "Syncing presentation"
	find presentation/docs/ -type d -exec chmod 711 '{}' \;
	find presentation/docs/ -type f -exec chmod 644 '{}' \;
	echo
	rsync -av --progress presentation/docs/* striga:~/soubory.trapa.cz/htdocs/rcourse/ || { echo "Error!" && exit 1; }
	echo
	# Data
	# csv, html, in, nexus, nwk, r, txt
	fi

echo "Done!"

exit
