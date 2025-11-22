#!/bin/bash

# Set the number of pairs to be tested
TOTAL_RUNS=266

# Set the output directory
OUTPUT_DIR="biMR_output"
LOG_DIR="$OUTPUT_DIR/logs"

# Create the output/log directory if it doesn't exist
mkdir -p "$LOG_DIR"

# path to the R script
R_SCRIPT="MR.R"

# Loop over iterations
for i in $(seq 1 $TOTAL_RUNS); do
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] Starting iteration $i..."

  LOG_FILE="$LOG_DIR/log_${i}.txt"

  # Skip if the log file already exists
  if [[ ! -f "$LOG_FILE" ]]; then

    # Run the R script and capture output to log
    Rscript "$R_SCRIPT" "$i" "$OUTPUT_DIR" > "$LOG_FILE" 2>&1

    # Check for "Error" in the log file
    if grep -q "Error" "$LOG_FILE"; then
      echo "[$(date '+%Y-%m-%d %H:%M:%S')] Error detected in iteration $i. Cleaning up..."

      # Extract output file name from log message (must match format: Output will be saved to: <filename>)
      OUTPUT_FILE=$(grep "Output will be saved to" "$LOG_FILE" | cut -d ':' -f2- | sed 's/^[[:space:]]*//' | tr -d '"')

      # Remove output file if it exists
      if [[ -n "$OUTPUT_FILE" && -f "$OUTPUT_DIR/$OUTPUT_FILE" ]]; then
        rm "$OUTPUT_DIR/$OUTPUT_FILE"
        echo "Deleted output file: $OUTPUT_DIR/$OUTPUT_FILE"
      fi

      # Remove the log file
      rm "$LOG_FILE"
      echo "Deleted log file: $LOG_FILE"
    fi
  else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Iteration $i already completed. Skipping."
  fi
done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] All runs completed."
