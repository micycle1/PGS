#!/usr/bin/env bash
set -eu

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
failed=0

test_sketch() {
  local source=$1 name=$2 sketch="$work/$2" log="$work/$2.log"
  local phase limit status
  cp -r "$source" "$sketch"
  mkdir -p "$sketch/code"
  cp target/PGS.jar "$sketch/code/"

  # Give compilation its own deadline. Only a running sketch may time out.
  for phase in build run; do
    limit=60
    if [[ $phase == run ]]; then limit=12; fi
    status=0
    timeout -k 5 "${limit}s" processing-java --sketch="$sketch" "--$phase" > "$log" 2>&1 || status=$?
    cat "$log"
    if [[ $phase == run && $status == 124 ]]; then status=0; fi
    if (( status != 0 )) || grep -Eiq 'exception|[[:alnum:]]*error([^[:alnum:]]|$)|^Caused by:' "$log"; then
      echo "::error file=$source$name.pde::$name failed during $phase"
      return 1
    fi
  done
}

# Limit concurrent compiler and sketch JVMs on the shared runner.
running=0
for source in examples/*/; do
  if (( running >= 4 )); then
    wait -n || failed=1
    running=$((running - 1))
  fi
  name=${source%/}
  name=${name##*/}
  test_sketch "$source" "$name" > "$work/$name.out" 2>&1 &
  running=$((running + 1))
done
while (( running > 0 )); do
  wait -n || failed=1
  running=$((running - 1))
done

for output in "$work"/*.out; do
  name=${output##*/}
  echo "::group::${name%.out}"
  cat "$output"
  echo "::endgroup::"
done
exit "$failed"
