#!/bin/sh

viewHelp () {
cat << EOF
# -----------------------------------------------------------------------------
# Wrapper script for divast-tvd that handles post-processing such as
# result compression and syncronisation
#
#   Usage:
#       $0 [OPTIONS] FILES...
#
#   Options:
#       -o [DIR]  Move compressed data to DIR (default:
#                   ~/workspace/divast-tvd-visualize/Wigborough)
#       -e        Copy compressed data to Dropbox
#
#   Where:
#       Each FILE is a divast-tvd input file
# -----------------------------------------------------------------------------
EOF
}

# Process command line options (add : after any option that requires an arg)
while getopts "o:eh" opt; do
	case $opt in
		o)
			STORAGE="$OPTARG"
			;;
		e)
			EXPORT=1
			;;
		h)
			viewHelp
			exit 1
			;;
		\?)
			viewHelp
			echo "\n  *** Invalid option: -$OPTARG ***\n"
			exit 1
			;;
		:)
			viewHelp
			echo "\n  *** Option -$OPTARG requires an argument ***\n"
			exit 1
			;;
	esac
done

# Remove options from argument list and check for args
shift $((OPTIND-1))
if [ "$#" -lt 1 ]; then
	viewHelp
	echo "\n  *** Please specify at least one input file ***\n"
	exit 1
fi

# Defaults
if [ ! "$STORAGE" ]; then
	STORAGE="/home/peet/workspace/divast-tvd-visualize/Wigborough"
fi

# Main directories
DIR="/home/peet/workspace/divast-tvd"
BIN="$DIR/bin/divast-tvd"
OUTDIR="$DIR/out"
INPDIR="$DIR/out/inp"
DROPBOX="/home/peet/Dropbox/results"

# Loop over each input file
for input in "$@"; do
	# Run model
	$BIN "$input"

	# Copy input files
	mkdir -p "$INPDIR" || exit 1
	rm -f "$INPDIR/"*
	while read line; do
		line=$(echo "$line" | sed -e "s/'//g")
		cp "$line" "$INPDIR"
	done < "$input"

	# Get output filename
	output=$(basename "$input" | sed 's/\.dat/_UVE&/')

	# Compress data
	cd "$OUTDIR"
	tarfile=$(date +%F_%H.%M)"_${output%_UVE.dat}.tar"
	tar -cf "$tarfile" "inp/" "$output"
	archive="${tarfile}.lrz"
	lrzip -o "$archive" "$tarfile"

	# Clean up
	if [ "$EXPORT" ]; then
		cp "$archive" "$DROPBOX"
	fi
	mv "$archive" "$STORAGE"
	rm "$tarfile" "$output"
	cd "$DIR"
done
