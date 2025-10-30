#!/bin/bash

echo "=== Coronavirus Drug Discovery Project ==="
echo "Project location: $(pwd)"
echo ""
echo "To run the project:"
echo "1. For Jupyter Notebook: jupyter notebook notebooks/01_coronavirus_bioactivity_data.ipynb"
echo "2. For Python script: python scripts/01_target_search.py"
echo "3. Install requirements: pip install -r requirements.txt"
echo ""
echo "Project structure:"
find . -type f -not -path "./.git/*" | sort
