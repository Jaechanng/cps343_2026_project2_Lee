#!/bin/bash
# Run report trials and save results.

result_file="result.txt"
num_trials=5

programs=(
    "./proj2-forloops"
    "./proj2-forloops-opt1"
    "./proj2-cblas-opt1"
    "./proj2-forloops-opt2"
    "./proj2-cblas-opt2"
)

matrices=(
    "A-100x100.dat"
    "A-500x500.dat"
    "A-1000x1000.dat"
)

threads=(
    "1"
    "2"
    "4"
)

echo "Project 2 timing results" > "$result_file"
echo "Trials per run: $num_trials" >> "$result_file"
echo "" >> "$result_file"

# Main report tests
for program in "${programs[@]}"
do
    for matrix in "${matrices[@]}"
    do
        for thread_count in "${threads[@]}"
        do
            ./run_trials.sh "$num_trials" "$program" "$matrix" "$thread_count" >> "$result_file"
        done
    done
done

echo "" >> "$result_file"
echo "Option 2 uneven thread tests" >> "$result_file"

# Option 2 only tests
./run_trials.sh "$num_trials" ./proj2-forloops-opt2 A-500x500.dat 3 >> "$result_file"
./run_trials.sh "$num_trials" ./proj2-cblas-opt2 A-500x500.dat 3 >> "$result_file"

echo "Results saved to $result_file"
