#!/bin/bash
# Record the colour kolach_pathways.html draws for every KO entry of every
# embedded map (the viewer's #audit=1 mode), using headless Chrome.
# Usage: bash audit.sh   (writes output/kolach_audit.json)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
PROFILE=$(mktemp -d)
trap 'rm -rf "$PROFILE"' EXIT
google-chrome --headless=new --no-sandbox --disable-gpu --virtual-time-budget=60000 \
    --user-data-dir="$PROFILE" --dump-dom "file://$HERE/output/kolach_pathways.html#audit=1" \
    2>/dev/null > "$PROFILE/dom.html"
python3 - "$PROFILE/dom.html" "$HERE/output/kolach_audit.json" <<'EOF'
import html, json, re, sys
match = re.search(r'<pre id="audit">(.*?)</pre>', open(sys.argv[1], encoding="utf-8").read(), re.S)
if not match:
    sys.exit("the viewer wrote no audit block")
data = json.loads(html.unescape(match.group(1)))
json.dump(data, open(sys.argv[2], "w"), sort_keys=True)
print(f"[validation] kolach drew {len(data['maps'])} maps for genome {data['genome']}")
EOF
