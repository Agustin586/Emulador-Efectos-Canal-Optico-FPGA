// Caracterización (D2.13): mariposa radix-4 DIF compleja de 4 entradas, exacta (W + 2 bits a la salida).
//   capa 1: s0 = a + c, s1 = b + d, d0 = a − c, d1 = b − d                    (W + 1 bits)
//   capa 2: X0 = s0 + s1, X2 = s0 − s1, X1 = d0 − j·d1, X3 = d0 + j·d1        (W + 2 bits; −j cableado)
// REG = 1: registro entre las dos capas (registro interno); REG = 0: las dos capas en un ciclo.
module bfly_r4 #(parameter W = 17, parameter REG = 0) (
    input  wire                clk,
    input  wire signed [W-1:0] ar_i, ai_i, br_i, bi_i, cr_i, ci_i, dr_i, di_i,
    output reg  signed [W+1:0] x0r_o, x0i_o, x1r_o, x1i_o, x2r_o, x2i_o, x3r_o, x3i_o
);
    reg signed [W-1:0] ar, ai, br, bi, cr, ci, dr, di;
    wire signed [W:0] s0r = ar + cr, s0i = ai + ci, s1r = br + dr, s1i = bi + di;
    wire signed [W:0] d0r = ar - cr, d0i = ai - ci, d1r = br - dr, d1i = bi - di;
    reg  signed [W:0] s0r_q, s0i_q, s1r_q, s1i_q, d0r_q, d0i_q, d1r_q, d1i_q;
    always @(posedge clk) begin
        ar <= ar_i; ai <= ai_i; br <= br_i; bi <= bi_i; cr <= cr_i; ci <= ci_i; dr <= dr_i; di <= di_i;
        s0r_q <= s0r; s0i_q <= s0i; s1r_q <= s1r; s1i_q <= s1i; d0r_q <= d0r; d0i_q <= d0i; d1r_q <= d1r; d1i_q <= d1i;
    end
    wire signed [W:0] t0r = REG ? s0r_q : s0r, t0i = REG ? s0i_q : s0i, t1r = REG ? s1r_q : s1r, t1i = REG ? s1i_q : s1i;
    wire signed [W:0] e0r = REG ? d0r_q : d0r, e0i = REG ? d0i_q : d0i, e1r = REG ? d1r_q : d1r, e1i = REG ? d1i_q : d1i;
    always @(posedge clk) begin
        x0r_o <= t0r + t1r; x0i_o <= t0i + t1i;
        x2r_o <= t0r - t1r; x2i_o <= t0i - t1i;
        // −j·(e1r + j·e1i) = e1i − j·e1r
        x1r_o <= e0r + e1i; x1i_o <= e0i - e1r;
        x3r_o <= e0r - e1i; x3i_o <= e0i + e1r;
    end
endmodule
