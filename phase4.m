%% ===================== PART 4: CODED MODULATION OVER AWGN =====================
% 1) BPSK + (7,4)    Hamming
% 2) BPSK + (15,11)  Hamming
% 3) 16-QAM + (255,131) BCH, compared with coded QPSK (same BCH code)
%
% Eb/N0 always refers to energy per INFORMATION bit:
%   energy per coded bit  Ec = R*Eb,   R = k/n,   Eb = 1,   N0 = Eb/(Eb/N0)
% Hard-decision decoding is used everywhere (MATLAB encode/decode, bchenc/bchdec).
% Requires: Communications Toolbox.
clear; clc; close all;

%% ===================== COMMON SETUP =====================
E_bit   = 1;
EbN0_dB = 0:1:12;
EbN0    = 10.^(EbN0_dB/10);

N_blk_hamming = 5e5;     % number of codewords per SNR point (Hamming)
N_blk_bch     = 4000;    % number of codewords per SNR point (BCH, decoding is slow)
N_sym_unc     = 2e6;     % symbols for uncoded references

%% ===================== PART 1: BPSK + (7,4) HAMMING =====================
n1 = 7;  k1 = 4;  R1 = k1/n1;
BER_h74 = run_coded('hamming', n1, k1, @mod_bpsk, EbN0_dB, N_blk_hamming, E_bit);

dmin_74 = hamming_dmin(3);
fprintf('(a) Minimum distance of the (7,4) Hamming code  = %d\n', dmin_74);

%% ===================== PART 2: BPSK + (15,11) HAMMING =====================
n2 = 15; k2 = 11; R2 = k2/n2;
BER_h1511 = run_coded('hamming', n2, k2, @mod_bpsk, EbN0_dB, N_blk_hamming, E_bit);

dmin_1511 = hamming_dmin(4);
fprintf('    Minimum distance of the (15,11) Hamming code = %d\n', dmin_1511);

%% ===================== PART 3: BCH (255,131): 16-QAM vs QPSK =====================
n3 = 255; k3 = 131; R3 = k3/n3; t3 = 18;      % BCH(255,131) corrects t = 18 errors
BER_bch_16qam = run_coded('bch', n3, k3, @mod_16qam, EbN0_dB, N_blk_bch, E_bit);
BER_bch_qpsk  = run_coded('bch', n3, k3, @mod_qpsk,  EbN0_dB, N_blk_bch, E_bit);

%% ===================== UNCODED REFERENCES (simulation) =====================
BER_bpsk_unc  = run_uncoded(@mod_bpsk,  EbN0_dB, N_sym_unc, E_bit);
BER_qpsk_unc  = run_uncoded(@mod_qpsk,  EbN0_dB, N_sym_unc, E_bit);
BER_16qam_unc = run_uncoded(@mod_16qam, EbN0_dB, N_sym_unc, E_bit);

%% ===================== THEORY =====================
% Uncoded
BER_bpsk_th  = 0.5 * erfc(sqrt(EbN0));
BER_qpsk_th  = 0.5 * erfc(sqrt(EbN0));
BER_16qam_th = (3/8) * erfc(sqrt(0.4 * EbN0));

% Coded (hard decision, bounded-distance decoder approximation):
%   Pb ~ (1/n) * sum_{j=t+1}^{n} j * C(n,j) * p^j * (1-p)^(n-j),  p = channel (coded-bit) error prob
p_bpsk_h74   = 0.5 * erfc(sqrt(R1 * EbN0));
p_bpsk_h1511 = 0.5 * erfc(sqrt(R2 * EbN0));
p_qpsk_bch   = 0.5 * erfc(sqrt(R3 * EbN0));
p_16qam_bch  = (3/8) * erfc(sqrt(0.4 * R3 * EbN0));

BER_h74_th       = block_ber_th(p_bpsk_h74,   n1, 1);
BER_h1511_th     = block_ber_th(p_bpsk_h1511, n2, 1);
BER_bch_qpsk_th  = block_ber_th(p_qpsk_bch,   n3, t3);
BER_bch_16qam_th = block_ber_th(p_16qam_bch,  n3, t3);

%% ===================== PLOT 1: BPSK + (7,4) Hamming =====================
figure;
semilogy(EbN0_dB, BER_h74,      'ro-', 'LineWidth', 1.2, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, BER_bpsk_unc, 'bs-', 'LineWidth', 1.2, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_h74_th,   'r--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BER_bpsk_th,  'b--', 'LineWidth', 1.2);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BPSK with (7,4) Hamming Code (AWGN)');
legend('(7,4) Hamming (sim)', 'Uncoded BPSK (sim)', ...
       '(7,4) Hamming (approx. th)', 'Uncoded BPSK (th)', 'Location', 'southwest');
ylim([1e-6 1]);

%% ===================== PLOT 2: BPSK + (15,11) Hamming =====================
figure;
semilogy(EbN0_dB, BER_h1511,    'ro-', 'LineWidth', 1.2, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, BER_bpsk_unc, 'bs-', 'LineWidth', 1.2, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_h1511_th, 'r--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BER_bpsk_th,  'b--', 'LineWidth', 1.2);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BPSK with (15,11) Hamming Code (AWGN)');
legend('(15,11) Hamming (sim)', 'Uncoded BPSK (sim)', ...
       '(15,11) Hamming (approx. th)', 'Uncoded BPSK (th)', 'Location', 'southwest');
ylim([1e-6 1]);

%% ===================== PLOT 3: BPSK, both Hamming codes =====================
figure;
semilogy(EbN0_dB, BER_bpsk_unc, 'bs-', 'LineWidth', 1.2, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, BER_h74,      'ro-', 'LineWidth', 1.2, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_h1511,    'g^-', 'LineWidth', 1.2, 'MarkerSize', 6);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BPSK: Uncoded vs (7,4) vs (15,11) Hamming');
legend('Uncoded BPSK', '(7,4) Hamming', '(15,11) Hamming', 'Location', 'southwest');
ylim([1e-6 1]);

%% ===================== PLOT 4: BCH(255,131): 16-QAM vs QPSK =====================
figure;
semilogy(EbN0_dB, BER_bch_16qam,   'md-', 'LineWidth', 1.2, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, BER_bch_qpsk,    'rs-', 'LineWidth', 1.2, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_16qam_unc,   'kd-', 'LineWidth', 1.0, 'MarkerSize', 5);
semilogy(EbN0_dB, BER_qpsk_unc,    'bs-', 'LineWidth', 1.0, 'MarkerSize', 5);
semilogy(EbN0_dB, BER_bch_16qam_th,'m--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BER_bch_qpsk_th, 'r--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BER_16qam_th,    'k--', 'LineWidth', 1.0);
semilogy(EbN0_dB, BER_qpsk_th,     'b--', 'LineWidth', 1.0);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BCH (255,131): Coded 16-QAM vs Coded QPSK (AWGN)');
legend('16-QAM + BCH (sim)', 'QPSK + BCH (sim)', ...
       '16-QAM uncoded (sim)', 'QPSK uncoded (sim)', ...
       '16-QAM + BCH (approx. th)', 'QPSK + BCH (approx. th)', ...
       '16-QAM uncoded (th)', 'QPSK uncoded (th)', 'Location', 'southwest');
ylim([1e-6 1]);

%% ===================== ANSWERS (check against your plots) =====================
% (a) d_min of the (7,4) Hamming code = 3  (computed above) -> corrects t = 1 error.
%
% (b) (7,4) Hamming, same Eb, transmit time ignored:
%     The code spends only Ec = (4/7)*Eb per coded bit, so each coded bit is noisier
%     (p is larger). With hard decisions, the gain from correcting 1 error only beats
%     this penalty above a crossover Eb/N0; below it the coded BER is WORSE than uncoded.
%     At high Eb/N0 the gain is real but small (a fraction of a dB to ~1 dB), so it is only
%     worth recommending if the operating point is above the crossover seen in Plot 1.
%
% (c) (15,11) Hamming: rate 11/15 is closer to 1, so the energy penalty is smaller, but
%     it still corrects only t = 1 error per 15 bits. The crossover moves and the gain is
%     again small; recommend it only above the crossover in Plot 2 (compare with Plot 3).
%
% 16-QAM vs QPSK with BCH(255,131): both use the same code (t = 18, R = 0.51). 16-QAM needs
%     ~4 dB more Eb/N0 than QPSK uncoded for the same BER, and the code's gain does not remove
%     this gap. QPSK is more power-efficient; 16-QAM sends 2x the bits per symbol (half the
%     bandwidth/time). Compare the curves in Plot 4.

%% ===================== LOCAL FUNCTIONS =====================
function ber = run_coded(codec, n, k, modem, EbN0_dB, N_blk, E_bit)
    % Encode -> modulate -> AWGN -> demodulate -> hard-decision decode -> BER
    R       = k / n;
    msg     = randi([0 1], N_blk, k);          % each row = one message block
    msg_col = reshape(msg.', [], 1);           % column stream (block after block)

    switch codec
        case 'hamming'
            code = encode(msg_col, n, k, 'hamming/binary');
        case 'bch'
            cw   = bchenc(gf(msg, 1), n, k);
            code = reshape(double(cw.x).', [], 1);
        otherwise
            error('Unknown codec');
    end
    code = double(code(:));

    ber = zeros(size(EbN0_dB));
    for i = 1:length(EbN0_dB)
        N0    = E_bit / 10^(EbN0_dB(i)/10);
        sigma = sqrt(N0/2);                    % std per real dimension
        Ec    = R * E_bit;                     % energy per coded bit

        rx = double(modem(code, Ec, sigma));   % demodulated hard bits

        switch codec
            case 'hamming'
                dec = decode(rx, n, k, 'hamming/binary');
                ber(i) = sum(dec(:) ~= msg_col) / numel(msg_col);
            case 'bch'
                rxm = gf(reshape(rx, n, []).', 1);
                dm  = bchdec(rxm, n, k);
                dec = double(dm.x);
                ber(i) = sum(dec(:) ~= msg(:)) / numel(msg);
        end
    end
end

function ber = run_uncoded(modem, EbN0_dB, N_sym, E_bit)
    % Uncoded reference: Ec = Eb
    bits = randi([0 1], N_sym * 4, 1);         % multiple of 4 bits for every modem
    ber  = zeros(size(EbN0_dB));
    for i = 1:length(EbN0_dB)
        N0    = E_bit / 10^(EbN0_dB(i)/10);
        sigma = sqrt(N0/2);
        rx    = double(modem(bits, E_bit, sigma));
        ber(i) = sum(rx ~= bits) / numel(bits);
    end
end

function bh = mod_bpsk(cb, Ec, sigma)
    % 0 -> -sqrt(Ec), 1 -> +sqrt(Ec); AWGN; hard decision
    x  = (2*cb(:) - 1) * sqrt(Ec);
    r  = x + sigma * randn(size(x));
    bh = (r > 0);
end

function bh = mod_qpsk(cb, Ec, sigma)
    % Gray QPSK: 2 bits/symbol, one bit per axis, amplitude sqrt(Ec) per axis
    L   = numel(cb);
    pad = mod(-L, 2);
    b   = [cb(:); zeros(pad,1)];
    b   = reshape(b, 2, []);                   % row1 -> I, row2 -> Q
    sI  = (2*b(1,:) - 1) * sqrt(Ec);
    sQ  = (2*b(2,:) - 1) * sqrt(Ec);
    rI  = sI + sigma * randn(size(sI));
    rQ  = sQ + sigma * randn(size(sQ));
    out = [rI > 0; rQ > 0];
    bh  = out(:);
    bh  = bh(1:L);
end

function bh = mod_16qam(cb, Ec, sigma)
    % Gray 16-QAM: 4 bits/symbol, Es = 4*Ec, avg symbol energy = 10*a^2
    L   = numel(cb);
    pad = mod(-L, 4);
    b   = [cb(:); zeros(pad,1)];
    b   = reshape(b, 4, []);                   % rows 1-2 -> I bits, rows 3-4 -> Q bits

    a       = sqrt(4 * Ec / 10);
    pam_map = [-3, -1, 3, 1];                  % 00->-3, 01->-1, 10->+3, 11->+1
    idx_I   = b(1,:)*2 + b(2,:) + 1;
    idx_Q   = b(3,:)*2 + b(4,:) + 1;
    sI      = a * pam_map(idx_I);
    sQ      = a * pam_map(idx_Q);

    rI = sI + sigma * randn(size(sI));
    rQ = sQ + sigma * randn(size(sQ));

    pam_demap = @(r) [r > 0; abs(r/a) < 2];
    out = [pam_demap(rI); pam_demap(rQ)];
    bh  = out(:);
    bh  = bh(1:L);
end

function dmin = hamming_dmin(m)
    % Minimum distance = minimum nonzero codeword weight (linear code)
    [~, G, n, k] = hammgen(m);
    msgs = dec2bin(0:2^k-1) - '0';
    cw   = mod(msgs * G, 2);
    w    = sum(cw, 2);
    dmin = min(w(w > 0));
    assert(size(cw,2) == n);
end

function Pb = block_ber_th(p, n, t)
    % Approx. post-decoding BER of a t-error-correcting (n,k) code, hard decision
    Pb = zeros(size(p));
    j  = (t+1):n;
    lc = gammaln(n+1) - gammaln(j+1) - gammaln(n-j+1);   % log C(n,j)
    for i = 1:length(p)
        pi_ = min(max(p(i), realmin), 1 - eps);
        Pb(i) = sum( (j/n) .* exp(lc + j*log(pi_) + (n-j)*log(1-pi_)) );
    end
end