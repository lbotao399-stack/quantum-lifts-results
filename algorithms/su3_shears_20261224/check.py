"""Replay the dotted-lift finite identities. No new block computation."""

if not __debug__:
    raise SystemExit("Assertions required")

import characters
import slots
import wedge
import direct


def detectors():
    # Use the pinned four-entry row and compare with the saved unit pairing.
    old = -8 * 72 * 286720 * sum(x * y for x, y in zip((6, -1, -1, 6), (-2, 1, -1, 0)))
    assert old == 1981808640
    # Choose one or two distinct central scalars and order ghosts +,-.
    single = sum(1 for i in range(10))
    double = sum(i != j for i in range(10) for j in range(10))
    assert (single, double) == (10, 90)
    vals = (9 * old, -single * 9 * old, double * 9 * old)
    assert vals == (17836277760, -178362777600, 1605264998400)
    print(
        "Three-colour projected pairings before the derivative quotient, j=72,73,74:",
        vals,
    )


if __name__ == "__main__":
    detectors()
    slots.run()
    direct.test_paths()
    wedge.run()
    characters.run()
    print("Dotted products and character checks passed.")
