#!/bin/bash

selectMergeDir()
{
	local selection
	[ -f "${OUTDIR}/.earlGrey_merge" ] || return 1
	selection=$(cat "${OUTDIR}/.earlGrey_merge")
	case "$selection" in
		loose) mergeDir="${OUTDIR}/${species}_mergedRepeats/looseMerge" ;;
		strict) mergeDir="${OUTDIR}/${species}_mergedRepeats" ;;
		*) return 1 ;;
	esac
	[ -f "${mergeDir}/${species}.filteredRepeats.bed" ] &&
		[ -f "${mergeDir}/${species}.filteredRepeats.gff" ] &&
		[ -f "${mergeDir}/${species}.filteredRepeats.beforeDivergence.gff" ] &&
		[ -f "${mergeDir}/${species}.filteredRepeats.summary" ]
}

 thmergeRep()
{
	local root="${OUTDIR}/${species}_mergedRepeats" backup selection
	local -a args
	if [ -d "$root" ] && [ -n "$(find "$root" -mindepth 1 -print -quit)" ]; then
		backup=$(mktemp -d "${OUTDIR}/.earlGrey_previous_merge.XXXXXXXX")
		mv -- "$root" "$backup/"
		echo "Preserved incomplete merge in $backup"
	fi
	mkdir -p "$root/looseMerge"
	rm -f "${OUTDIR}/.earlGrey_merge"
	args=(-f "$genome" -s "$species" -u "${OUTDIR}/${species}_RepeatMasker_Against_Custom_Library/$(basename "$genome").out"
		-q "${OUTDIR}/${species}_RepeatMasker_Against_Custom_Library/$(basename "$genome").tbl"
		-t "$ProcNum" -b "$dict" -m "$margin")
	if [ -s "$helitron_gff" ]; then args+=(-e "$helitron_gff"); fi
	mergeDir="$root/looseMerge"
	if "${SCRIPT_DIR}/rcMergeRepeatsLoose" "${args[@]}" -d "$mergeDir" &&
		[ -f "${mergeDir}/${species}.filteredRepeats.bed" ] &&
		[ -f "${mergeDir}/${species}.filteredRepeats.gff" ] &&
		[ -f "${mergeDir}/${species}.filteredRepeats.summary" ]; then
		selection=loose
	else
		echo "ERROR: loose merge failed; trying strict merge..." >&2
		backup=$(mktemp -d "${OUTDIR}/.earlGrey_failed_loose.XXXXXXXX")
		mv -- "$root/looseMerge" "$backup/"
		mergeDir="$root"
		if ! "${SCRIPT_DIR}/rcMergeRepeats" "${args[@]}" -d "$mergeDir" ||
			[ ! -f "${mergeDir}/${species}.filteredRepeats.bed" ] ||
			[ ! -f "${mergeDir}/${species}.filteredRepeats.gff" ] ||
			[ ! -f "${mergeDir}/${species}.filteredRepeats.summary" ]; then
			echo "ERROR: strict merge also failed; check the RepeatMasker output and logs." >&2
			exit 2
		fi
		selection=strict
	fi
	awk '{OFS="\t"}{print $1, $2, $3, $4, $5, $6, $7, $8, toupper($9)}' \
		"${mergeDir}/${species}.filteredRepeats.gff" > "${mergeDir}/${species}.filteredRepeats.beforeDivergence.gff"
	printf '%s\n' "$selection" > "${OUTDIR}/.earlGrey_merge"
}
