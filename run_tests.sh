#!/bin/bash

set -u

timeLimit="450"
testcasePool=("public1" "public2" "public3" "public4")

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$scriptDir"
outputDir="$root/output"
testcaseDir="$root/testcase"
verifyBin="$root/verifier/verify"

execPath="${1:-./bin/main}"
if [[ "$execPath" != /* ]]; then
    execPath="$root/${execPath#./}"
fi

mkdir -p "$outputDir"
chmod u+x "$verifyBin" 2>/dev/null

function usage() {
    echo "Usage: $0 [executable_path]"
    echo ""
    echo "Default executable_path: ./bin/main"
    echo "Example:"
    echo "  $0"
    echo "  $0 ./bin/hw4"
}

function execute() {
    local testcase="$1"
    local inputFile="$testcaseDir/$testcase.txt"
    local outputFile="$outputDir/$testcase.out.txt"

    if [[ ! -x "$execPath" ]]; then
        echo "N/A"
        return
    fi

    local log
    log="$(timeout "$timeLimit" /usr/bin/time -p "$execPath" "$inputFile" "$outputFile" 2>&1 >/dev/null)"
    local status=$?

    if [[ $status -eq 124 ]]; then
        echo "TLE"
    elif [[ $status -ne 0 ]]; then
        echo "RE"
    elif [[ "$log" =~ real[[:space:]]+([0-9.]+) ]]; then
        echo "${BASH_REMATCH[1]}"
    else
        echo "N/A"
    fi
}

function verify() {
    local testcase="$1"
    local outputFile="$outputDir/$testcase.out.txt"

    if [[ ! -s "$outputFile" ]]; then
        echo "Output file is missing or empty."
        return
    fi

    local log
    log="$("$verifyBin" "$testcaseDir/$testcase.txt" "$outputFile")"

    if echo "$log" | grep -Fq "[Error  ]"; then
        echo "$(echo "$log" | grep -F "[Error  ]" | tail -n 1)"
    elif echo "$log" | grep -Fq "[Success]"; then
        local overflow
        local wirelength
        overflow="$(echo "$log" | grep "Total overflow" | awk '{print $NF}')"
        wirelength="$(echo "$log" | grep "Total wirelength" | awk '{print $NF}')"
        echo "success $overflow $wirelength"
    else
        echo "Verifier failed unexpectedly."
    fi
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    usage
    exit 0
fi

echo "+------------------------------------------------+"
echo "|        HW4 quick local test runner             |"
echo "+------------------------------------------------+"
echo "root:       $root"
echo "executable: $execPath"
echo "time limit: ${timeLimit}s"
echo ""

if [[ ! -x "$execPath" ]]; then
    echo "Executable not found or not executable: $execPath"
    if [[ -x "$root/bin/hw4" ]]; then
        echo "Hint: this repo currently has ./bin/hw4, so you can run:"
        echo "  $0 ./bin/hw4"
    fi
    exit 1
fi

rm -f "$outputDir"/public*.out.txt

printf "%10s | %10s | %12s | %10s | %s\n" "testcase" "overflow" "wirelength" "runtime" "status"
echo "-----------|------------|--------------|------------|--------"

failed=0
for testcase in "${testcasePool[@]}"; do
    overflow="N/A"
    wirelength="N/A"
    status="success"

    runtime="$(execute "$testcase")"
    if [[ "$runtime" == "N/A" ]]; then
        status="Executable file is not found."
        failed=1
    elif [[ "$runtime" == "TLE" ]]; then
        status="Time limit exceeded."
        failed=1
    elif [[ "$runtime" == "RE" ]]; then
        status="Runtime error."
        failed=1
    else
        verifyStatus="$(verify "$testcase")"
        if [[ "$verifyStatus" =~ ^success[[:space:]]+([0-9]+)[[:space:]]+([0-9]+)$ ]]; then
            overflow="${BASH_REMATCH[1]}"
            wirelength="${BASH_REMATCH[2]}"
        else
            status="$verifyStatus"
            failed=1
        fi
    fi

    printf "%10s | %10s | %12s | %10s | %s\n" "$testcase" "$overflow" "$wirelength" "$runtime" "$status"
done

exit "$failed"
