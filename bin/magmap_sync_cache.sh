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

  --genome_store_dir  (default: magmap_genomes)
  --prokka_store_dir  (default: magmap_prokka)
  --bakta_store_dir   (default: magmap_bakta)
      The store directories, the same path on both machines. Use absolute paths.

  --dry-run   list what would be copied, copy nothing

Entries missing at the source are listed at the end: they still have to be
downloaded or annotated, which the run does on its own.
EOF
}

direction='' host='' manifest='' dry=''
genomes_store_dir=magmap_genomes prokka_store_dir=magmap_prokka bakta_store_dir=magmap_bakta

while [ $# -gt 0 ]; do
    case "$1" in
        --pull | --push) direction="${1#--}" ;;
        --host) host="$2"; shift ;;
        --manifest) manifest="$2"; shift ;;
        --genome_store_dir) genomes_store_dir="$2"; shift ;;
        --prokka_store_dir) prokka_store_dir="$2"; shift ;;
        --bakta_store_dir) bakta_store_dir="$2"; shift ;;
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

for store in genomes prokka bakta; do
    root_var="${store}_store_dir"
    root="${!root_var}"
    root="${root%/}"
    # The "./" keeps rsync from reading an accession that starts with # or ; as a comment
    awk -F'\t' -v s="$store" 'NR > 1 && $1 == s { print "./" $2 }' "$manifest" > "$tmp/$store.list"
    [ -s "$tmp/$store.list" ] || continue

    if [ "$direction" = pull ]; then
        from="$host:$root/" to="$root/"
    else
        from="$root/" to="$host:$root/"
    fi

    # rsync exits 23 when some listed entries are missing at the source, which is reported below
    rc=0
    rsync -rt $dry --files-from="$tmp/$store.list" "$from" "$to" 2> "$tmp/$store.err" || rc=$?
    # errno 2 is "No such file", in whatever language the source machine speaks
    grep -E '^rsync: .*link_stat ".*" failed: .*\(2\)$' "$tmp/$store.err" > "$tmp/$store.missing" || true
    other=$(grep -v -F -x -f "$tmp/$store.missing" "$tmp/$store.err" | grep -v '^rsync error: some files/attrs were not transferred' || true)
    if [ "$rc" -ne 0 ] && { [ "$rc" -ne 23 ] || [ -n "$other" ]; }; then
        cat "$tmp/$store.err" >&2
        exit "$rc"
    fi
    sed "s|^[^\"]*\"\(.*\)\" failed: .*|\1|; s|^.*$root/||; s|^\./||; s|^|$store\t|" "$tmp/$store.missing" >> "$tmp/missing.tsv"
    echo "$store: $(wc -l < "$tmp/$store.list") entries listed"
done

if [ -s "$tmp/missing.tsv" ]; then
    echo "Missing at the source ($(wc -l < "$tmp/missing.tsv")):"
    cat "$tmp/missing.tsv"
else
    echo "All listed entries were found at the source."
fi
