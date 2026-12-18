#!/bin/sh
# Rebuild static/css/tailwind.css from the utility classes used in the templates.
# Needs the Tailwind CSS v4 standalone CLI (https://github.com/tailwindlabs/tailwindcss/releases):
#   TAILWIND_BIN=/path/to/tailwindcss ./app/wizard/tailwind/build.sh [--watch]
set -e
cd "$(dirname "$0")"
"${TAILWIND_BIN:-tailwindcss}" -i input.css -o ../static/css/tailwind.css --minify "$@"
