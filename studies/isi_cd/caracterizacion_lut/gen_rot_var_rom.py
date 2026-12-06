"""Genera rtl/rot_var_rom_c<C>.v (D2.13): rotador variable con ROM de C palabras, para la caracterización.

La ROM es la de un carril real de la FFT de 16 carriles (``notebooks/utils_09d.lane_table``): el carril
con más valores no triviales de la primera frontera, en (128, 32) (C = 8) y en (384, 192) (C = 24).
Cada palabra guarda los tres coeficientes del producto de 3 DSP, K1 = C, K2 = S − C y K3 = C + S, en
W_c + 1 bits (los que entran al puerto B del DSP48E2): así el 1 trivial (2^(W_c − 1)) es exacto.
Uso (desde esta carpeta, con el venv del golden y emulador-fixed instalado): python gen_rot_var_rom.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "notebooks"))
import utils_09d as ud  # noqa: E402
from emulador.quantization import to_int  # noqa: E402

W_D, W_C, LANES = 17, 12, 16
CASES = {8: ud.DECOMPS_128[ud.BASE], 24: list(ud.DECOMPS_384.values())[0]}


def codes(e: int, L: int) -> tuple[int, int]:
    """(C, S) de W_L^e en <W_c, 1> con AC_RND; los triviales, exactos (±2^(W_c − 1) entra en W_c + 1 bits)."""
    one = 1 << (W_C - 1)
    if e % (L // 4) == 0:
        return {0: (one, 0), 1: (0, -one), 2: (-one, 0), 3: (0, one)}[(e // (L // 4)) % 4]
    w = np.exp(-2j * np.pi * e / L)
    c, s = to_int(np.array([w]), W_C, 1, rounding="half_up")
    return int(c[0]), int(s[0])


def lane(plan):
    tab = [r for r in ud.lane_table(plan, LANES) if r["clase"] == "var"]
    return max(tab, key=lambda r: (r["distintos no triviales"], len(set(r["valores"]))))


def module(C: int, plan) -> str:
    r = lane(plan)
    Wk = W_C + 1
    aw = max((C - 1).bit_length(), 1)
    rows = []
    for addr, e in enumerate(r["valores"]):
        c, s = codes(e, plan.L)
        k = [c, s - c, c + s]
        assert all(-(1 << (Wk - 1)) <= v < (1 << (Wk - 1)) for v in k), k
        rows.append(f"            {aw}'d{addr}: begin k1 = {k[0]}; k2 = {k[1]}; k3 = {k[2]}; end  // W_{plan.L}^{e}")
    body = "\n".join(rows)
    return f"""// Generado por gen_rot_var_rom.py (D2.13), NO es el diseño: rotador variable (a + jb)(C + jS) con ROM de
// {C} palabras delante del puerto B del DSP48E2 (3 productos, como rot_const_dsp):
//   p1 = K1·(a + b), p2 = K2·a, p3 = K3·b, K1 = C, K2 = S − C, K3 = C + S;  re = p1 − p3, im = p1 + p2.
// ROM: carril {r['carril']} de la frontera {r['frontera']} de la FFT de L = {plan.L} con 16 carriles
// ({r['distintos no triviales']} valores no triviales); palabras de W_c + 1 = {Wk} bits (el 1 trivial, exacto).
module rot_var_rom_c{C} #(parameter WD = {W_D}, parameter WC = {W_C}) (
    input  wire                    clk,
    input  wire [{aw - 1}:0]             addr_i,
    input  wire signed [WD-1:0]    a_i, b_i,
    output reg  signed [WD+WC+1:0] re_o, im_o
);
    reg [{aw - 1}:0] addr;
    reg signed [WC:0] k1, k2, k3;         // salida de la ROM (combinacional)
    reg signed [WC:0] k1r, k2r, k3r;      // registro del coeficiente (BREG)
    reg signed [WD-1:0] a, b, a2, b2;
    reg signed [WD:0]   s_ab;
    (* use_dsp = "yes" *) reg signed [WD+WC+1:0] p1, p2, p3;
    always @(*) begin
        k1 = 0; k2 = 0; k3 = 0;
        case (addr)
{body}
            default: begin k1 = 0; k2 = 0; k3 = 0; end
        endcase
    end
    always @(posedge clk) begin
        addr <= addr_i; a <= a_i; b <= b_i;
        k1r <= k1; k2r <= k2; k3r <= k3;
        s_ab <= a + b; a2 <= a; b2 <= b;
        p1 <= k1r * s_ab; p2 <= k2r * a2; p3 <= k3r * b2;
        re_o <= p1 - p3; im_o <= p1 + p2;
    end
endmodule
"""


if __name__ == "__main__":
    for C, plan in CASES.items():
        assert plan.L // LANES == C
        (HERE / "rtl" / f"rot_var_rom_c{C}.v").write_text(module(C, plan))
        print(f"rtl/rot_var_rom_c{C}.v")
