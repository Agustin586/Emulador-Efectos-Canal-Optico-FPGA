// Generado por gen_rot_var_rom.py (D2.13), NO es el diseño: rotador variable (a + jb)(C + jS) con ROM de
// 8 palabras delante del puerto B del DSP48E2 (3 productos, como rot_const_dsp):
//   p1 = K1·(a + b), p2 = K2·a, p3 = K3·b, K1 = C, K2 = S − C, K3 = C + S;  re = p1 − p3, im = p1 + p2.
// ROM: carril 1 de la frontera 0 de la FFT de L = 128 con 16 carriles
// (4 valores no triviales); palabras de W_c + 1 = 13 bits (el 1 trivial, exacto).
module rot_var_rom_c8 #(parameter WD = 17, parameter WC = 12) (
    input  wire                    clk,
    input  wire [2:0]             addr_i,
    input  wire signed [WD-1:0]    a_i, b_i,
    output reg  signed [WD+WC+1:0] re_o, im_o
);
    reg [2:0] addr;
    reg signed [WC:0] k1, k2, k3;         // salida de la ROM (combinacional)
    reg signed [WC:0] k1r, k2r, k3r;      // registro del coeficiente (BREG)
    reg signed [WD-1:0] a, b, a2, b2;
    reg signed [WD:0]   s_ab;
    (* use_dsp = "yes" *) reg signed [WD+WC+1:0] p1, p2, p3;
    always @(*) begin
        k1 = 0; k2 = 0; k3 = 0;
        case (addr)
            3'd0: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_128^0
            3'd1: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_128^0
            3'd2: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_128^0
            3'd3: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_128^0
            3'd4: begin k1 = 2046; k2 = -2146; k3 = 1946; end  // W_128^1
            3'd5: begin k1 = 1375; k2 = -2892; k3 = -142; end  // W_128^17
            3'd6: begin k1 = -100; k2 = -1946; k3 = -2146; end  // W_128^33
            3'd7: begin k1 = -1517; k2 = 142; k3 = -2892; end  // W_128^49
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
