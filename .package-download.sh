download_archive() {
    local logfile
    logfile=$(mktemp "${TMPDIR:-/tmp}/irma-download.XXXXXX") || return 1
    curl -L --proto '=https' --tlsv1.2 -sSf --output "$archive" "$url" 2> "$logfile" \
        || wget --https-only --secure-protocol=TLSv1_2 -nv -O "$archive" "$url" 2>> "$logfile" \
        || {
            echo -e "\nERROR: could not download with curl or wget.\n  url = $url" >> "$logfile"
            cat "$logfile" >&2
            rm "$logfile" 2> /dev/null
            return 1
        }
    rm "$logfile" 2> /dev/null
    return 0
}
