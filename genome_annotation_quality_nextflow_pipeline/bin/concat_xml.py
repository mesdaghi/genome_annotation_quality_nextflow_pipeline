#!/usr/bin/env python3
"""
Concatenates multiple InterProScan XML files (protein-matches format)
into a single merged XML file.

The files are streamed: each <protein> element is read, written to the
output and then freed, so memory use stays small however large the
inputs are. (The previous version built the whole merged document in
memory, which ran out of memory on large proteomes.)

Usage:
    python concat_xml.py                          # merges all *.xml in cwd -> merged_output.xml
    python concat_xml.py -o my_output.xml         # custom output filename
    python concat_xml.py -p "chunk_*.xml"         # custom glob pattern
    python concat_xml.py a.xml b.xml -o out.xml   # explicit file list
"""

import glob
import sys
import argparse
from lxml import etree


def parse_args():
    parser = argparse.ArgumentParser(description="Merge InterProScan XML files.")
    parser.add_argument(
        "files", nargs="*",
        help="Explicit list of XML files to merge (overrides --pattern)"
    )
    parser.add_argument(
        "-p", "--pattern",
        default="*.xml",
        help="Glob pattern for input files (default: '*.xml')"
    )
    parser.add_argument(
        "-o", "--output",
        default="merged_output.xml",
        help="Output filename (default: merged_output.xml)"
    )
    return parser.parse_args()


def read_root(path):
    """Tag, attributes and namespace map of a file's root element, read
    without loading the rest of the file."""
    for _, elem in etree.iterparse(path, events=("start",)):
        return elem.tag, dict(elem.attrib), dict(elem.nsmap)
    sys.exit(f"ERROR: {path} has no root element")


def stream_proteins(path):
    """Yield each <protein> element that sits directly under the root,
    freeing it (and everything before it) once the caller is done."""
    for event, elem in etree.iterparse(path, events=("end",)):
        parent = elem.getparent()
        if parent is None or parent.getparent() is not None:
            continue  # the root itself, or something nested deeper
        if etree.QName(elem).localname == "protein":
            yield elem
        # Free this element and any earlier siblings still attached to the root
        elem.clear()
        while elem.getprevious() is not None:
            del parent[0]


def main():
    args = parse_args()

    if args.files:
        input_files = sorted(args.files)
    else:
        input_files = sorted(glob.glob(args.pattern))

    if not input_files:
        print(f"No files matched. Exiting.")
        sys.exit(1)

    print(f"Found {len(input_files)} file(s) to merge:")
    for f in input_files:
        print(f"  {f}")

    root_tag, root_attrib, root_nsmap = read_root(input_files[0])

    total_proteins = 0

    with etree.xmlfile(args.output, encoding="UTF-8") as xf:
        xf.write_declaration()
        with xf.element(root_tag, attrib=root_attrib, nsmap=root_nsmap):
            xf.write("\n")
            for filepath in input_files:
                file_tag, _, _ = read_root(filepath)
                if file_tag != root_tag:
                    print(f"  WARNING: {filepath} root is {file_tag}, expected {root_tag}")
                n = 0
                for protein in stream_proteins(filepath):
                    xf.write(protein, pretty_print=True)
                    n += 1
                print(f"  {filepath}: {n} protein(s)")
                total_proteins += n

    print(f"\nDone. Merged {total_proteins} protein(s) from {len(input_files)} file(s).")
    print(f"Output written to: {args.output}")


if __name__ == "__main__":
    main()
