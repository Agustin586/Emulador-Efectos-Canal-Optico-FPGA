// Generado por gen_rot_var_rom.py (D2.13), NO es el diseño: rotador variable (a + jb)(C + jS) con ROM de
// 24 palabras delante del puerto B del DSP48E2 (3 productos, como rot_const_dsp):
//   p1 = K1·(a + b), p2 = K2·a, p3 = K3·b, K1 = C, K2 = S − C, K3 = C + S;  re = p1 − p3, im = p1 + p2.
// ROM: carril 1 de la frontera 0 de la FFT de L = 384 con 16 carriles
// (16 valores no triviales); palabras de W_c + 1 = 13 bits (el 1 trivial, exacto).
module rot_var_rom_c24 #(parameter WD = 17, parameter WC = 12) (
    input  wire                    clk,
    input  wire [4:0]             addr_i,
    input  wire signed [WD-1:0]    a_i, b_i,
    output reg  signed [WD+WC+1:0] re_o, im_o
);
    reg [4:0] addr;
    reg signed [WC:0] k1, k2, k3;         // salida de la ROM (combinacional)
    reg signed [WC:0] k1r, k2r, k3r;      // registro del coeficiente (BREG)
    reg signed [WD-1:0] a, b, a2, b2;
    reg signed [WD:0]   s_ab;
    (* use_dsp = "yes" *) reg signed [WD+WC+1:0] p1, p2, p3;
    always @(*) begin
        k1 = 0; k2 = 0; k3 = 0;
        case (addr)
            5'd0: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd1: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd2: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd3: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd4: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd5: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd6: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd7: begin k1 = 2048; k2 = -2048; k3 = 2048; end  // W_384^0
            5'd8: begin k1 = 2047; k2 = -2081; k3 = 2013; end  // W_384^1
            5'd9: begin k1 = 1969; k2 = -2531; k3 = 1407; end  // W_384^17
            5'd10: begin k1 = 1757; k2 = -2810; k3 = 704; end  // W_384^33
            5'd11: begin k1 = 1424; k2 = -2896; k3 = -48; end  // W_384^49
            5'd12: begin k1 = 995; k2 = -2785; k3 = -795; end  // W_384^65
            5'd13: begin k1 = 498; k2 = -2485; k3 = -1489; end  // W_384^81
            5'd14: begin k1 = -34; k2 = -2014; k3 = -2082; end  // W_384^97
            5'd15: begin k1 = -562; k2 = -1407; k3 = -2531; end  // W_384^113
            5'd16: begin k1 = 2047; k2 = -2114; k3 = 1980; end  // W_384^2
            5'd17: begin k1 = 1739; k2 = -2820; k3 = 658; end  // W_384^34
            5'd18: begin k1 = 965; k2 = -2771; k3 = -841; end  // W_384^66
            5'd19: begin k1 = -67; k2 = -1980; k3 = -2114; end  // W_384^98
            5'd20: begin k1 = -1081; k2 = -658; k3 = -2820; end  // W_384^130
            5'd21: begin k1 = -1806; k2 = 841; k3 = -2771; end  // W_384^162
            5'd22: begin k1 = -2047; k2 = 2114; k3 = -1980; end  // W_384^194
            5'd23: begin k1 = -1739; k2 = 2820; k3 = -658; end  // W_384^226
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
