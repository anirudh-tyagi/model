#!/bin/bash

# FTIR Analysis Flask App Start Script

echo "🔬 Starting FTIR Analysis Flask Application..."
echo ""

# Activate virtual environment if it exists
if [ -d "venv" ]; then
    source venv/bin/activate
fi

# Run the Flask app
python app.py
