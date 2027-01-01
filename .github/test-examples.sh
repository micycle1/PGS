#!/usr/bin/env bash
set -eu

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
failed=0
# Xvfb has no desktop accessibility bus.
export NO_AT_BRIDGE=1

test_sketch() {
  local source=$1 name=$2 sketch="$work/$2" log="$work/$2.log"
  local phase limit status
  cp -r "$source" "$sketch"
  mkdir -p "$sketch/code"
  cp target/PGS.jar "$sketch/code/"

  # Give compilation its own deadline. Only a running sketch may time out.
  for phase in build run; do
    echo "[examples] $name: $phase" >&3
    limit=60
    if [[ $phase == run ]]; then limit=12; fi
    status=0
    timeout -k 5 "${limit}s" processing-java --sketch="$sketch" "--$phase" > "$log" 2>&1 || status=$?
    cat "$log"
    if [[ $phase == run && $status == 124 ]]; then status=0; fi
    # GTK can still warn about the missing bus. Keep the warning in the log.
    if (( status != 0 )) || grep -Ev 'dbind-WARNING.*AT-SPI: Error retrieving accessibility bus address:' "$log" |
        grep -Eiq 'exception|[[:alnum:]]*error([^[:alnum:]]|$)|^Caused by:'; then
      echo "::error file=$source$name.pde::$name failed during $phase"
      return 1
    fi
  done
}

# Only the parent emits log groups, in completion order (Bash 5.1+).
declare -A jobs_by_pid=()
sources=(examples/*/)
completed=0
report_next() {
  local pid name result=PASS
  if ! wait -n -p pid; then
    failed=1
    result=FAIL
  fi
  name=${jobs_by_pid[$pid]}
  unset "jobs_by_pid[$pid]"
  completed=$((completed + 1))
  local heading="[$completed/${#sources[@]}] $name $result"
  if [[ $result == FAIL ]]; then
    printf '::group::\033[1;31m%s\033[0m\n' "$heading"
  else
    echo "::group::$heading"
  fi
  cat "$work/$name.out"
  echo "::endgroup::"
}

for source in "${sources[@]}"; do
  if (( ${#jobs_by_pid[@]} >= 4 )); then report_next; fi
  name=${source%/}
  name=${name##*/}
  test_sketch "$source" "$name" 3>&1 > "$work/$name.out" 2>&1 &
  jobs_by_pid[$!]=$name
done
while (( ${#jobs_by_pid[@]} )); do
  report_next
done
exit "$failed"
