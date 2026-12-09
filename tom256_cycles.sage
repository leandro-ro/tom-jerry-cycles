# Tom-256 parameters and regressions for the original cycle.
import os

load(os.path.join(os.path.dirname(globals().get("__file__", "")), "cm_cycles.sage"))

# Historical names: tom_p = paper q (Tom field), tom_q = paper p (P-256 field).
# Tom-256 parameters:
tom_p = ZZ(0xffffffff0000000100000000000000017e72b42b30e7317793135661b1c4b117)
tom_q = ZZ(0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff)
tom_d = 4155
# Tom-256 curve coefficients and base point (the fixed base curve, over F_p)
tom_a = tom_p - 3                              # a = -3
tom_b = ZZ(0xb441071b12f4a0366fb552f8e21ed4ac36b06aceeb354224863e60f20219fc56)
tom_Gx = ZZ(0x03)
tom_Gy = ZZ(0x5a6dd32df58708e64e97345cbe66600decd9d538a351bb3c30b4954925b1f02d)

def tom256cycle():
    candidates, _ = cycle_candidates(tom_q, tom_p, tom_d, 12)
    return candidates


def check_tom_model(E):
    # Original Tom-256 coefficients: ZKAttest, Table 1.
    # https://eprint.iacr.org/2021/1183
    F = E.base_field()
    a = F(0x776679e96d94aff61a5fb6d256dece8a9162868d9a3fcbcead27946509c31405)
    b = F(0xc0450ed15e63704c6dfdd9be22fd6bbdfe5f4ccbc43c4d88a2ec905a2af4fef7)
    scale = F(0xf2cbfe8504612adfc0771a58a43bcb9a3a9c2f99cb956984be9b650410b33ac2)
    assert scale != 0
    assert scale**4*a == E.a4() and scale**6*b == E.a6()
    return {"original_a": hex(ZZ(a)), "original_b": hex(ZZ(b)),
            "scale": hex(ZZ(scale)), "coefficient_checks": True}


if __name__ == "__main__":
    selftest()
    tom = EllipticCurve(GF(tom_p), [tom_a, tom_b])
    assert basepoint(tom) == tom(tom_Gx, tom_Gy)
    generate_cycle(
        "tom256", tom, tom_q, tom_d, class_number=12,
        tom_model=check_tom_model(tom), swu_z=-10, report="construction.json",
        expected_b=(0x2cdd09a8723361a77749f36302fe09a79ec56761e2e3edd12d14768f57a8e397,
                    0x50d2a7be3c7c586c79bbc5cb3ba21b6036c2aca09cc644b99610eca832d88ef1),
        expected_generator=(3, 0x698e3fd821a7c568cacca91a44e6496f5c94348cca22df1cc838c72ee0bbc78a),
    )
