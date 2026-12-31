#!/usr/bin/env python3
"""Launch the BioLens web workbench."""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))


def main() -> None:
    parser = argparse.ArgumentParser(description="BioLens web server")
    parser.add_argument("--host", default=os.environ.get("BIOLENS_HOST", "127.0.0.1"))
    parser.add_argument("--port", type=int, default=int(os.environ.get("BIOLENS_PORT", "8765")))
    parser.add_argument("--reload", action="store_true")
    args = parser.parse_args()
    import uvicorn
    print(f"BioLens starting at http://{args.host}:{args.port}")
    uvicorn.run("app.main:app", host=args.host, port=args.port, reload=args.reload,
                log_level="info")


if __name__ == "__main__":
    main()
