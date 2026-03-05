#!/bin/bash

PARAM_FILE="parameter_combinations_base_scrope_c400.txt"
LINES_PER_TASK=${LINES_PER_TASK:-20}

if [ ! -f "$PARAM_FILE" ]; then
  echo "Parameter file $PARAM_FILE not found. Run gen_para_base_scrope_c400.sh first." >&2
  exit 1
fi

TOTAL_LINES=$(wc -l < "$PARAM_FILE")
if [ "$TOTAL_LINES" -eq 0 ]; then
  echo "Parameter file is empty; nothing to schedule." >&2
  exit 1
fi

if [ "$LINES_PER_TASK" -lt 1 ]; then
  LINES_PER_TASK=20
fi

TASK_COUNT=$(( (TOTAL_LINES + LINES_PER_TASK - 1) / LINES_PER_TASK ))

rm -f task_mapping.txt

for TASK_ID in $(seq 1 $TASK_COUNT); do
  START_LINE=$(( (TASK_ID - 1) * LINES_PER_TASK + 1 ))
  if [ $START_LINE -gt $TOTAL_LINES ]; then
    break
  fi
  END_LINE=$(( TASK_ID * LINES_PER_TASK ))
  if [ $END_LINE -gt $TOTAL_LINES ]; then
    END_LINE=$TOTAL_LINES
  fi
  echo "$TASK_ID $START_LINE $END_LINE" >> task_mapping.txt
done

echo "Task mapping for base_scrope_c400 written to task_mapping.txt"
