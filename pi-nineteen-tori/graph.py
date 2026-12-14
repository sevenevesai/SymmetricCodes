"""Verify the complete graph of four noncyclic rotation classes."""

from time import perf_counter
from flint import ctx

from certify import verify
from ambient import check_ranks
from rotations import endpoints, d3, tetrahedron
from projective import higher, verify as projective


def main():
    start = perf_counter()
    ctx.prec = 192
    for q in (2, 3):
        projective(q)
    higher()
    pieces = 256
    parts = 128
    curves = [verify(b, pieces) for b in (0, 1)]
    third = verify(2, parts)
    endpoints(curves, pieces)
    d3(curves, pieces, third, parts)
    tetrahedron(curves[1], pieces, third, parts)
    for b, curve in enumerate(curves):
        check_ranks(curve, 2, pieces, b)
    check_ranks(third, 3, parts, 2)
    print(
        f"PASS four vertices, six edges, three rank-70 families in {perf_counter()-start:.2f} s"
    )


if __name__ == "__main__":
    main()
