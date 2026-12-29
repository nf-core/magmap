#!/usr/bin/env bash
# Copy the cache entries listed in a magmap cache manifest between two machines with rsync.
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: magmap_sync_cache.sh (--pull | --push) --host HOST --manifest FILE [options]

  --pull      run on the pipeline machine: fetch the entries from HOST, the machine with the cache
  --push      run on the cache machine: send the entries to HOST, the pipeline machine
  --host      name of the other machine, as ssh knows it (user@host)
  --manifest  selection/cache_manifest.tsv from a run with --stop_after_selection
  --dry-run   list what would be copied, copy nothing

The manifest lists entries in up to four stores. Give the directory of each store
that the manifest uses, on this machine and on the other one:

  store      this machine      the other machine       default on this machine
  genomes    --genome_dir      --remote_genome_dir     magmap_genomes
  prokka     --prokka_dir      --remote_prokka_dir     magmap_prokka
  bakta      --bakta_dir       --remote_bakta_dir      magmap_bakta
  kofamscan  --kofamscan_dir   --remote_kofamscan_dir  magmap_kofamscan

The directories on the other machine have no default. Use absolute paths: a
relative path is relative to the current directory here and to the home
directory there.

Entries missing at the source are listed at the end: the pipeline downloads or
annotates them when it is run without --stop_after_selection.
EOF
}

declare -A here=( [genomes]=magmap_genomes [prokka]=magmap_prokka [bakta]=magmap_bakta [kofamscan]=magmap_kofamscan )
declare -A there=()
direction='' host='' manifest='' dry=''

while [ $# -gt 0 ]; do
    case "$1" in
        --host | --manifest | --genome_dir | --prokka_dir | --bakta_dir | --kofamscan_dir | --remote_*_dir)
            [ $# -ge 2 ] || { echo "Missing value for $1" >&2; exit 2; } ;;&
        --pull | --push) direction="${1#--}" ;;
        --host) host="$2"; shift ;;
        --manifest) manifest="$2"; shift ;;
        --genome_dir) here[genomes]="$2"; shift ;;
        --prokka_dir | --bakta_dir | --kofamscan_dir) opt="${1#--}"; here[${opt%_dir}]="$2"; shift ;;
        --remote_genome_dir) there[genomes]="$2"; shift ;;
        --remote_prokka_dir | --remote_bakta_dir | --remote_kofamscan_dir) opt="${1#--remote_}"; there[${opt%_dir}]="$2"; shift ;;
        --dry-run) dry=--dry-run ;;
        -h | --help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
    shift
done

if [ -z "$direction" ] || [ -z "$host" ] || [ -z "$manifest" ]; then
    usage >&2
    exit 2
fi
if [ "$(head -n 1 "$manifest")" != "$(printf 'store\trelpath')" ]; then
    echo "$manifest is not a magmap cache manifest (first line should be 'store<TAB>relpath')" >&2
    exit 2
fi

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

for store in genomes prokka bakta kofamscan; do
    if awk -F'\t' -v s="$store" 'NR > 1 && $1 == s { found = 1 } END { exit !found }' "$manifest" && [ -z "${there[$store]:-}" ]; then
        echo "The manifest has $store entries: give the $store directory on the other machine with --remote_${store/genomes/genome}_dir" >&2
        exit 2
    fi
done

for store in genomes prokka bakta kofamscan; do
    # The "./" keeps rsync from reading an entry that starts with # or ; as a comment
    awk -F'\t' -v s="$store" 'NR > 1 && $1 == s { print "./" $2 }' "$manifest" > "$tmp/$store.list"
    [ -s "$tmp/$store.list" ] || continue

    local_dir="${here[$store]%/}"
    remote_dir="${there[$store]%/}"

    # rsync creates only the last level of a destination directory
    rsync_path=rsync
    if [ "$direction" = pull ]; then
        from="$host:$remote_dir/" to="$local_dir/" source_dir="$remote_dir"
        [ -n "$dry" ] || mkdir -p "$local_dir"
    else
        from="$local_dir/" to="$host:$remote_dir/" source_dir="$local_dir"
        [ -n "$dry" ] || rsync_path="mkdir -p '$remote_dir' && rsync"
    fi

    # rsync exits 23 when some listed entries are missing at the source, which is reported below
    rc=0
    rsync -rtL $dry --rsync-path="$rsync_path" --files-from="$tmp/$store.list" "$from" "$to" 2> "$tmp/$store.err" || rc=$?
    # errno 2 is "No such file", in whatever language the source machine speaks
    grep -E '^rsync: .*link_stat ".*" failed: .*\(2\)$' "$tmp/$store.err" > "$tmp/$store.missing" || true
    other=$(grep -v -F -x -f "$tmp/$store.missing" "$tmp/$store.err" | grep -v '^rsync error: some files/attrs were not transferred' || true)
    if [ "$rc" -ne 0 ] && { [ "$rc" -ne 23 ] || [ -n "$other" ]; }; then
        cat "$tmp/$store.err" >&2
        exit "$rc"
    fi
    sed "s|^[^\"]*\"\(.*\)\" failed: .*|\1|; s|^.*$source_dir/||; s|^\./||; s|^|$store\t|" "$tmp/$store.missing" >> "$tmp/missing.tsv"
    echo "$store: $(wc -l < "$tmp/$store.list") entries listed"
done

if [ -s "$tmp/missing.tsv" ]; then
    echo "Missing at the source ($(wc -l < "$tmp/missing.tsv")):"
    cat "$tmp/missing.tsv"
else
    echo "All listed entries were found at the source."
fi
