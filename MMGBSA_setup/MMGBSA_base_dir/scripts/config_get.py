#!/usr/bin/env python3
from __future__ import annotations

import argparse
import yaml


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("config")
    ap.add_argument("key")
    ap.add_argument("--index", type=int)
    args = ap.parse_args()

    with open(args.config) as handle:
        cfg = yaml.safe_load(handle)

    value = cfg
    for part in args.key.split("."):
        value = value[part]

    if args.index is not None:
        value = value[args.index]

    if value is None:
        print("")
    elif isinstance(value, bool):
        print("true" if value else "false")
    else:
        print(value)


if __name__ == "__main__":
    main()
