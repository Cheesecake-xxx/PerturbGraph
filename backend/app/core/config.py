from pathlib import Path
import os

ROOT = Path(__file__).resolve().parents[3]
CORS_ORIGINS = os.environ.get('PERTURBGRAPH_CORS', 'http://localhost:5173,http://127.0.0.1:5173').split(',')
CPU_THREADS = 4
