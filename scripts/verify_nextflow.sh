#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  printf 'Usage: bash scripts/verify_nextflow.sh NEW_RUN_DIR [fixture|docker|ci_image [IMAGE]]\n' >&2
  exit 2
fi

repo="$(cd "$(dirname "$0")/.." && pwd -P)"
profile="${2:-fixture}"
image="${3:-}"
case "$profile" in
  fixture) [[ -z "$image" ]] || { printf 'The fixture profile uses host tools.\n' >&2; exit 2; } ;;
  docker|ci_image) [[ -n "$image" ]] || { printf 'Supply a pinned image for this profile.\n' >&2; exit 2; } ;;
  *) printf 'Unknown profile: %s\n' "$profile" >&2; exit 2 ;;
esac

mkdir -p "$(dirname "$1")"
mkdir "$1"
test_root="$(cd "$1" && pwd -P)"
cd "$test_root"
engine="${NEXTFLOW_BIN:-nextflow}"
revision="$(git -C "$repo" rev-parse HEAD)"
python3 "$repo/scripts/make_fixture.py" --out input

rejection_exit=0
python3 "$repo/src/validate.py" --counts input/missing_pair_counts.tsv --samples input/missing_pair_samples.tsv \
  --reference control --target treated --out rejected || rejection_exit="$?"
if [[ "$rejection_exit" != 2 ]]; then
  printf 'Expected the controlled broken design to exit 2, got %s.\n' "$rejection_exit" >&2
  exit 1
fi

run_fixture() {
  local name="$1"
  local work_dir="$2"
  shift 2
  "$engine" -log "$name.nextflow.log" run "$repo/main.nf" -name "$name" -profile "$profile" \
    -work-dir "$work_dir" -with-trace "$name.trace.tsv" -with-report "$name.execution.html" \
    --counts input/counts.tsv --samples input/samples.tsv --source input/source_receipt.json \
    --reference control --target treated --comparison_audit rejected/design_audit.json \
    --outdir "$test_root/$name" --revision "$revision" --container_image "$image" "$@"
}

run_fixture ledger_cold "$test_root/work-a"
run_fixture ledger_cached "$test_root/work-a" -resume ledger_cold
run_fixture ledger_rebuilt "$test_root/work-b"

python3 "$repo/scripts/compare_runs.py" ledger_cold ledger_cached > cached-comparison.json
python3 "$repo/scripts/compare_runs.py" ledger_cold ledger_rebuilt > rebuilt-comparison.json
python3 - <<'PY'
import csv
from pathlib import Path

expected_names = {"VALIDATE", "FIT", "REPORT"}
for run, state in (("ledger_cold", "COMPLETED"), ("ledger_cached", "CACHED"), ("ledger_rebuilt", "COMPLETED")):
    with Path(f"{run}.trace.tsv").open(newline="") as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    observed = {row["name"].split()[0]: row["status"] for row in rows}
    if len(rows) != 3 or set(observed) != expected_names or set(observed.values()) != {state}:
        raise SystemExit(f"unexpected task states for {run}: {observed}")
    print(f"{run}: {observed}")
PY

if [[ "$profile" == fixture ]]; then
  Rscript --vanilla "$repo/tests/check_fit.R" input/counts.tsv input/samples.tsv \
    ledger_cold/fit/de_results.tsv control treated input/truth.tsv | tee direct-baseline.log
else
  docker run --rm --network none -v "$test_root:/verify:ro" -v "$repo:/ledger:ro" "$image" \
    Rscript --vanilla /ledger/tests/check_fit.R /verify/input/counts.tsv /verify/input/samples.tsv \
    /verify/ledger_cold/fit/de_results.tsv control treated /verify/input/truth.tsv | tee direct-baseline.log
fi

python3 - <<'PY'
import csv
from pathlib import Path

with Path("input/samples.tsv").open(newline="") as source:
    rows = list(csv.reader(source, delimiter="\t"))
rows[-1][2] = "unregistered"
with Path("input/changed-samples.tsv").open("x", newline="") as target:
    csv.writer(target, delimiter="\t", lineterminator="\n").writerows(rows)
PY
mutation_exit=0
"$engine" -log ledger_mutation.nextflow.log run "$repo/main.nf" -name ledger_mutation -profile "$profile" \
  -resume ledger_cold -work-dir "$test_root/work-a" -with-trace ledger_mutation.trace.tsv \
  --counts input/counts.tsv --samples input/changed-samples.tsv --source input/source_receipt.json \
  --reference control --target treated --outdir "$test_root/ledger_mutation" \
  --revision "$revision" --container_image "$image" || mutation_exit="$?"
if [[ "$mutation_exit" == 0 || -d ledger_mutation/fit ]]; then
  printf 'The changed sample-sheet value should stop the fit.\n' >&2
  exit 1
fi
python3 - <<'PY'
import csv
from pathlib import Path
import json

with Path("ledger_mutation.trace.tsv").open(newline="") as file:
    rows = list(csv.DictReader(file, delimiter="\t"))
if len(rows) != 1 or rows[0]["name"].split()[0] != "VALIDATE" or rows[0]["status"] != "FAILED":
    raise SystemExit(f"the changed metadata did not fail in VALIDATE: {rows}")
audit = json.loads((Path(rows[0]["workdir"]) / "design/design_audit.json").read_text())
if audit["status"] != "rejected" or "UNEXPECTED_CONDITION" not in {issue["code"] for issue in audit["issues"]}:
    raise SystemExit("missing the expected condition diagnosis")
print("Changed sample-sheet value invalidated validation and blocked the fit.")
PY

# An ordinary user can supply only counts and a sample sheet. Exercise the
# empty optional path lists through all three processes, including reporting.
"$engine" -log ledger_provided.nextflow.log run "$repo/main.nf" -name ledger_provided -profile "$profile" \
  -work-dir "$test_root/work-a" --counts input/counts.tsv --samples input/samples.tsv \
  --reference control --target treated --outdir "$test_root/ledger_provided" \
  --revision "$revision" --container_image "$image"
python3 - <<'PY'
import json
from pathlib import Path

manifest = json.loads(Path("ledger_provided/report/run_manifest.json").read_bytes())
if manifest["status"] != "fitted" or manifest["data_kind"] != "provided":
    raise SystemExit("The workflow did not report the supplied count matrix as a completed fit.")
if manifest["source_receipt"] is not None or manifest["rejected_example_audit"] is not None:
    raise SystemExit("An omitted optional input was recorded as present.")
PY
