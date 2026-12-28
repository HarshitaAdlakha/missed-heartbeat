#!/bin/sh
# Run every line of a job file as an Octave command, N workers in parallel.
# usage: sh run_jobs.sh jobs_all.txt 7   (set OCTAVE=/path/to/octave-cli if needed)
OCT="${OCTAVE:-/c/Program Files/GNU Octave/Octave-11.3.0/mingw64/bin/octave-cli.exe}"
mkdir -p ../results/logs
cat "$1" | xargs -d '\n' -P "${2:-4}" -I{} sh -c '
  tag=$(echo "$2" | cut -d"'"'"'" -f2)
  "$1" -q --eval "$2" >> "../results/logs/$tag.txt" 2>&1
  echo "finished $tag"' _ "$OCT" {}
