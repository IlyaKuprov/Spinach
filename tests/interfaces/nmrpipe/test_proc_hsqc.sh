#!/bin/sh
# Run from the Spinach root with tcsh installed
set -eu
script=$PWD/interfaces/nmrpipe/proc_hsqc.com
sandbox=$(mktemp -d)
trap 'rm -rf -- "$sandbox"' EXIT
cd "$sandbox"

# Fail at the first transform and record the scratch path
mkdir sample_nmrpipe_work
touch sample_nmrpipe_work/sentinel
cat > nmrPipe <<'STUB'
#!/bin/sh
dirname "$6" >> paths
exit 1
STUB
chmod +x nmrPipe
export NMRBIN=$PWD

# Each invocation must release its private directory, even on failure
for run in 1 2; do
    if tcsh -f "$script" sample "$run.ft2"; then exit 1; fi
    test -f sample_nmrpipe_work/sentinel
    test ! -e "$(tail -1 paths)"
done
test "$(sort -u paths | wc -l)" -eq 2
