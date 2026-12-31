#!/usr/bin/env bash
# Report every compile error of a failed CI build at once, not only the first one ninja stopped on.
#   ./scripts/ci_report_compile_errors.sh <build dir>
log=build_errors.log
errors() { grep -E '^/[^:]+:[0-9]+:[0-9]+: (fatal )?error:' "$log" | sort -u | sed -E "s#^${GITHUB_WORKSPACE}/##"; }

echo "::group::All compile errors"
cmake --build "$1" --config Release -- -k 0 > "$log" 2>&1
grep -E 'error:|FAILED:' -A4 "$log" | head -600
echo "::endgroup::"

# Also as annotations, which the API serves without signing in: all errors in one, then the first few on their lines.
all=$(errors | head -150 | awk '{ gsub(/%/, "%25"); printf "%s%%0A", $0 }')
[ -n "$all" ] && echo "::error title=All compile errors::$all"
errors | head -50 | sed -E 's#^([^:]+):([0-9]+):([0-9]+): (fatal )?error: (.*)#::error file=\1,line=\2,col=\3::\5#'
exit 0
