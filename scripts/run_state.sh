#!/bin/bash

prepareGenomeCopy()
{
	originalGenome=$(realpath -e -- "$genome")
	mkdir -p "${OUTDIR}/.earlGrey_prepared"
	genome="${OUTDIR}/.earlGrey_prepared/$(basename "$originalGenome")"
	if [ ! -f "$genome" ]; then
		cp -- "$originalGenome" "${genome}.tmp"
		mv -- "${genome}.tmp" "$genome"
	fi
}

prepareRunState()
{
	local manifest="${OUTDIR}/.earlGrey_options"
	local current previous has_manifest=no
	current=$(printf '%q\n' "$@")
	if [ -f "$manifest" ]; then
		has_manifest=yes
		previous=$(cat "$manifest")
		if [ "$current" != "$previous" ]; then
			echo "ERROR: Result-affecting options or input libraries changed; use a fresh output directory." >&2
			exit 1
		fi
	elif [ -d "$OUTDIR" ] && [ -n "$(find "$OUTDIR" -type f -print -quit)" ]; then
		echo "ERROR: Existing run has no options manifest; its settings cannot be verified. Use a fresh output directory." >&2
		exit 1
	fi

	mkdir -p "$OUTDIR"
	if [ "${checksumResume:-no}" = yes ]; then
		local hash_file="${OUTDIR}/.earlGrey_genome.sha256"
		local hash old_hash="" backup item
		hash=$(sha256sum "$genome" | cut -d' ' -f1)
		if [ -f "$hash_file" ]; then old_hash=$(cat "$hash_file"); fi
		if [ "$has_manifest" = yes ] && [ "$hash" != "$old_hash" ]; then
			backup=$(mktemp -d "${OUTDIR}/.earlGrey_previous.XXXXXXXX")
			echo "Input genome changed or was not verified; preserving previous results in $backup"
			for item in "${species}_RepeatMasker" "${species}_Curated_Library" \
				"${species}_Database" "${species}_RepeatModeler" "${species}_strainer" \
				"${species}_RepeatMasker_Against_Custom_Library" "${species}_RepeatLandscape" \
				"${species}_mergedRepeats" "${species}_summaryFiles" "${species}_heliano" \
				.earlGrey_stamps .earlGrey_prepared .earlGrey_merge; do
				if [ -e "$OUTDIR/$item" ]; then mv -- "$OUTDIR/$item" "$backup/"; fi
			done
		fi
		printf '%s\n' "$hash" > "${hash_file}.tmp"
		mv "${hash_file}.tmp" "$hash_file"
	else
		rm -f "${OUTDIR}/.earlGrey_genome.sha256"
	fi
	printf '%s\n' "$current" > "${manifest}.tmp"
	mv "${manifest}.tmp" "$manifest"
}
