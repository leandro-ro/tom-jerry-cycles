# ZKAttest, Table 1, T-384 row: https://eprint.iacr.org/2021/1183
import os

load(os.path.join(os.path.dirname(globals().get("__file__", "")), "cm_cycles.sage"))

if __name__ == "__main__":
    selftest()
    p = 2**384 - 2**128 - 2**96 + 2**32 - 1  # NIST P-384 base field
    q = 0xfffffffffffffffffffffffffffffffffffffffffffffffeaf5f689f8669fb41b08d5f5edffd26599c434bbd978917c5
    a = 0x821dfdc940e7f074ac481f8b2870c48962cce56abd72dfc42813a944cea15df78dc0a2d97fbf031ed26c9076826940ba
    b = 0x9b5b584b655fdcb087d37f8c4fee893c0499223db5e004c674ea0dee48a4ec0c9e9f684099f2a51c62a2cce400cb1e4b
    tom = EllipticCurve(GF(q), [a, b])
    # Scaling the published Tom model to a=-3 would require a fourth root of -3/a.
    assert not (GF(q)(-3)/tom.a4()).is_square()
    tom_model = {"original_a": hex(a), "original_b": hex(b), "scale": "0x1",
                 "minus3_over_a_is_square": False}
    generate_cycle(
        "tom384", tom, p, 619, class_number=5,
        tom_model=tom_model, swu_z=-20, report="construction384.json",
        expected_b=(0x209983aa08af2dc3e9e75eda4af7a13df422e5d3a567b233990a13beb40892559ea41f7d64948fe9df04ec985cfff506,
                    0xfa9415204eebc167931955bd7605ae297f22db3b58c0bae4bd3b3062f42210e89616a8d06e63cfa986e75baebac2eb26),
        expected_generator=(1, 0x5362d9d3d174eb4535abcbf8fb6be65713d681322656c1c24b8c310b0215e24d6fa85c664035e8b7dbd4743ab49f9eea),
    )
