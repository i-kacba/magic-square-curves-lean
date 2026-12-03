#!/usr/bin/env python3
"""Rebuild the conic ideals from the contact data without using the source kernels."""

import argparse
import json
from pathlib import Path
from subprocess import run


def quadratic(matrix, point):
    return "+".join(
        f"({point[i] * point[j]})*{matrix}[{i + 1},{j + 1}]"
        for i in range(3)
        for j in range(3)
    )


def check(entry, singular):
    # M is the primal conic matrix. A contact at a specified point with
    # specified tangent L requires M*P proportional to L.
    code = [
        "ring Q=0,(a,b,c,d,e,f,h),dp;",
        "matrix M[3][3]=a,b,c,b,d,e,c,e,f;",
        "matrix A[3][3]=d*f-e^2,c*e-b*f,b*e-c*d,"
        "c*e-b*f,a*f-c^2,b*c-a*e,b*e-c*d,b*c-a*e,a*d-b^2;",
    ]
    equations = ["h*det(M)-1"]
    for point, line in entry["contacts"]:
        equations.append(quadratic("M", point))
        if line:
            normal = [
                "(" + "+".join(f"({point[j]})*M[{i + 1},{j + 1}]" for j in range(3)) + ")"
                for i in range(3)
            ]
            equations.extend(
                f"({line[j]})*{normal[i]}-({line[i]})*{normal[j]}"
                for i, j in ((0, 1), (0, 2), (1, 2))
            )
    equations.extend(quadratic("A", line) for line in entry["extra_tangent"])
    code.extend(
        [
            f"ideal I={','.join(equations)};",
            'print("DIMENSION="+string(dim(std(I))));',
            "quit;",
        ]
    )
    result = run(
        [singular, "-q", "--no-rc"], input="\n".join(code),
        capture_output=True, text=True, check=True,
    )
    if result.stderr or result.stdout.strip() != "DIMENSION=-1":
        raise ArithmeticError(result.stdout + result.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("contacts", type=Path)
    parser.add_argument("--singular", default="Singular")
    args = parser.parse_args()
    systems = [json.loads(line) for line in args.contacts.read_text().splitlines()]
    systems = [entry for entry in systems if "system" in entry]
    assert [entry["system"] for entry in systems] == list(range(21))
    for entry in systems:
        check(entry, args.singular)
    print(f"{len(systems)} conic systems have empty nonsingular locus")
