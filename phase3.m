%% ===================== PHASE 3: OFDM SYSTEM SIMULATION =====================
% Digital Communications Project - Part 3
% 256-Subcarrier OFDM with Rate 1/5 Repetition Coding & Matrix Interleaver
% Modulations: BPSK and 16-QAM
% Channels: Rayleigh Flat Fading & Frequency-Selective Fading (Freq. Domain)
clear; clc; close all;

%% ===================== COMMON SETUP =====================
N_fft   = 256;                      % Number of OFDM subcarriers (256-point IFFT/FFT)
N_cp    = round(N_fft/5);           % Cyclic Prefix length (N_fft / 5)
N_ofdm  = 20000;                    % Number of OFDM symbols per SNR point
EbN0_dB = 0:2:26;                   % Eb/N0 range in dB
EbN0    = 10.^(EbN0_dB / 10);

%% ===================== PART 1: BPSK OFDM (4 CASES) =====================
fprintf('Simulating BPSK OFDM (4 cases)...\n');
BER_bpsk_flat_uncoded = sim_ofdm_ber('BPSK', false, 'flat',           EbN0_dB, N_ofdm, N_fft, N_cp);
BER_bpsk_flat_coded   = sim_ofdm_ber('BPSK', true,  'flat',           EbN0_dB, N_ofdm, N_fft, N_cp);
BER_bpsk_fs_uncoded   = sim_ofdm_ber('BPSK', false, 'freq_selective', EbN0_dB, N_ofdm, N_fft, N_cp);
BER_bpsk_fs_coded     = sim_ofdm_ber('BPSK', true,  'freq_selective', EbN0_dB, N_ofdm, N_fft, N_cp);

%% ===================== PART 2: 16-QAM OFDM (4 CASES) =====================
fprintf('Simulating 16-QAM OFDM (4 cases)...\n');
BER_16qam_flat_uncoded = sim_ofdm_ber('16QAM', false, 'flat',           EbN0_dB, N_ofdm, N_fft, N_cp);
BER_16qam_flat_coded   = sim_ofdm_ber('16QAM', true,  'flat',           EbN0_dB, N_ofdm, N_fft, N_cp);
BER_16qam_fs_uncoded   = sim_ofdm_ber('16QAM', false, 'freq_selective', EbN0_dB, N_ofdm, N_fft, N_cp);
BER_16qam_fs_coded     = sim_ofdm_ber('16QAM', true,  'freq_selective', EbN0_dB, N_ofdm, N_fft, N_cp);

%% ===================== THEORETICAL REFERENCES =====================
f = @(c, g) 0.5 * (1 - sqrt((c * g) ./ (1 + c * g)));

% Uncoded Rayleigh theoretical BER (same for Flat & Freq-Selective)
BER_bpsk_uncoded_th  = f(1, EbN0);
BER_16qam_uncoded_th = (3/4)*f(0.4, EbN0) + (1/2)*f(3.6, EbN0) - (1/4)*f(10, EbN0);

% Coded Freq-Selective theoretical BER (Hard-decision majority vote of 5 independent copies)
maj5 = @(p) 10*(p.^3).*((1-p).^2) + 5*(p.^4).*(1-p) + (p.^5);
p_bpsk_c  = f(1, EbN0 / 5);

BER_bpsk_fs_coded_th  = maj5(p_bpsk_c);

% Exact MSB and LSB error probabilities for 16-QAM at Ec/N0 = EbN0/5
p_msb = 0.5*f(0.4, EbN0/5) + 0.5*f(3.6, EbN0/5);
p_lsb = f(0.4, EbN0/5) + 0.5*f(3.6, EbN0/5) - 0.5*f(10, EbN0/5);
BER_16qam_fs_coded_th = 0.5 * (maj5(p_msb) + maj5(p_lsb));

%% ===================== PLOT 1: BPSK OFDM (4 CASES) =====================
figure;
semilogy(EbN0_dB, BER_bpsk_flat_uncoded, 'bo-',  'LineWidth', 1.3, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, BER_bpsk_flat_coded,   'rs-',  'LineWidth', 1.3, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_bpsk_fs_uncoded,   'g^--', 'LineWidth', 1.3, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_bpsk_fs_coded,     'kd-',  'LineWidth', 1.4, 'MarkerSize', 6);

% Theoretical verification curves
semilogy(EbN0_dB, BER_bpsk_uncoded_th,   'b:',   'LineWidth', 1.2);
semilogy(EbN0_dB, BER_bpsk_fs_coded_th,  'm--',  'LineWidth', 1.2);

grid on;
xlabel('SNR = E_b/N_0 (dB)');
ylabel('BER');
title('OFDM BER Performance: BPSK (Flat vs. Frequency-Selective, Coded vs. Uncoded)');
legend('Flat Fading - No Coding (sim)', ...
       'Flat Fading - Rate 1/5 Coded (sim)', ...
       'Freq. Selective - No Coding (sim)', ...
       'Freq. Selective - Rate 1/5 Coded (sim)', ...
       'Uncoded Rayleigh (theory)', ...
       'Freq. Selective Coded (theory)', ...
       'Location', 'southwest');
ylim([1e-5 1]);

%% ===================== PLOT 2: 16-QAM OFDM (4 CASES) =====================
figure;
semilogy(EbN0_dB, BER_16qam_flat_uncoded, 'bo-',  'LineWidth', 1.3, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, BER_16qam_flat_coded,   'rs-',  'LineWidth', 1.3, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_16qam_fs_uncoded,   'g^--', 'LineWidth', 1.3, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_16qam_fs_coded,     'kd-',  'LineWidth', 1.4, 'MarkerSize', 6);

% Theoretical verification curves
semilogy(EbN0_dB, BER_16qam_uncoded_th,   'b:',   'LineWidth', 1.2);
semilogy(EbN0_dB, BER_16qam_fs_coded_th,  'm--',  'LineWidth', 1.2);

grid on;
xlabel('SNR = E_b/N_0 (dB)');
ylabel('BER');
title('OFDM BER Performance: 16-QAM (Flat vs. Frequency-Selective, Coded vs. Uncoded)');
legend('Flat Fading - No Coding (sim)', ...
       'Flat Fading - Rate 1/5 Coded (sim)', ...
       'Freq. Selective - No Coding (sim)', ...
       'Freq. Selective - Rate 1/5 Coded (sim)', ...
       'Uncoded Rayleigh (theory)', ...
       'Freq. Selective Coded (theory)', ...
       'Location', 'southwest');
ylim([1e-5 1]);

%% ===================== EXTRA - PLOT 3: BPSK vs 16-QAM =====================
figure;
semilogy(EbN0_dB, BER_bpsk_flat_uncoded,  'b--o', 'LineWidth', 1.2, 'MarkerSize', 5); hold on;
semilogy(EbN0_dB, BER_bpsk_fs_coded,      'b-d',  'LineWidth', 1.4, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_16qam_flat_uncoded, 'm--s', 'LineWidth', 1.2, 'MarkerSize', 5);
semilogy(EbN0_dB, BER_16qam_fs_coded,     'm-^',  'LineWidth', 1.4, 'MarkerSize', 6);

grid on;
xlabel('SNR = E_b/N_0 (dB)');
ylabel('BER');
title('OFDM Comparison: BPSK vs 16-QAM (Uncoded vs. Coded Frequency-Selective)');
legend('BPSK - Uncoded', 'BPSK - Coded Freq. Selective', ...
       '16-QAM - Uncoded', '16-QAM - Coded Freq. Selective', ...
       'Location', 'southwest');
ylim([1e-5 1]);

fprintf('Simulation completed successfully.\n');

%% ===================== LOCAL HELPER FUNCTIONS =====================

function BER = sim_ofdm_ber(mod_type, use_coding, ch_type, EbN0_dB, N_ofdm, N_fft, N_cp)
    % 1. Configure modulation & interleaver dimensions
    if strcmp(mod_type, 'BPSK')
        k_mod = 1;                    % 1 bit per subcarrier
        R_int = 32; C_int = 8;        % 32 x 8 = 256 bits/symbol
    elseif strcmp(mod_type, '16QAM')
        k_mod = 4;                    % 4 bits per subcarrier
        R_int = 32; C_int = 32;       % 32 x 32 = 1024 bits/symbol
    else
        error('Unsupported modulation type.');
    end

    N_bits_sym = N_fft * k_mod;       % 256 (BPSK) or 1024 (16-QAM)
    a_16qam    = sqrt(4 / 10);        % Scale factor for Es = 4*Ec (with Ec = 1)

    % 2. Configure repetition coding parameters
    if use_coding
        rep    = 5;
        R_c    = 1 / rep;
        N_info = floor(N_bits_sym / rep);      % 51 (BPSK) or 204 (16-QAM)
        N_pad  = N_bits_sym - N_info * rep;    % 1 (BPSK) or 4 (16-QAM)
    else
        rep    = 1;
        R_c    = 1;
        N_info = N_bits_sym;                   % 256 (BPSK) or 1024 (16-QAM)
        N_pad  = 0;
    end

    % 3. Noise std per real/imag dimension (Ec = 1 => Eb = 1/Rc)
    EbN0  = 10.^(EbN0_dB / 10);
    N0    = (1 / R_c) ./ EbN0;
    sigma = sqrt(N0 / 2);

    % ---- TRANSMITTER ----
    % Data Generation (N_info x N_ofdm)
    data_bits = randi([0 1], N_info, N_ofdm);

    % Repetition Coding + Zero Padding (N_bits_sym x N_ofdm)
    if use_coding
        coded_bits = [repelem(data_bits, rep, 1); zeros(N_pad, N_ofdm)];
    else
        coded_bits = data_bits;
    end

    % Matrix Block Interleaver (N_bits_sym x N_ofdm)
    int_bits = block_interleave(coded_bits, R_int, C_int);

    % Mapper (N_fft x N_ofdm)
    X_freq = map_symbols(int_bits, mod_type, a_16qam);

    % Unitary 256-point IFFT (N_fft x N_ofdm)
    x_time = sqrt(N_fft) * ifft(X_freq, N_fft, 1);

    % Add Cyclic Prefix ((N_fft + N_cp) x N_ofdm = 307 x N_ofdm)
    x_cp = [x_time(end - N_cp + 1 : end, :); x_time];

    % ---- CHANNEL & RECEIVER LOOP OVER SNR ----
    BER = zeros(size(EbN0_dB));

    for k = 1:length(EbN0_dB)
        % Channel
        if strcmp(ch_type, 'flat')
            % Rayleigh flat fading (1 tap per OFDM symbol)
            h    = sqrt(0.5) * (randn(1, N_ofdm) + 1j * randn(1, N_ofdm));
            n    = sigma(k)  * (randn(size(x_cp)) + 1j * randn(size(x_cp)));
            y_cp = x_cp .* h + n;
        else
            % Frequency-selective fading (independent Rayleigh per subcarrier in freq. domain)
            H          = sqrt(0.5) * (randn(N_fft, N_ofdm) + 1j * randn(N_fft, N_ofdm));
            X_in       = (1 / sqrt(N_fft)) * fft(x_cp(N_cp + 1 : end, :), N_fft, 1);
            x_faded    = sqrt(N_fft) * ifft(H .* X_in, N_fft, 1);
            x_faded_cp = [x_faded(end - N_cp + 1 : end, :); x_faded];
            n          = sigma(k) * (randn(size(x_faded_cp)) + 1j * randn(size(x_faded_cp)));
            y_cp       = x_faded_cp + n;
        end

        % Receiver: Remove Cyclic Prefix (256 x N_ofdm)
        y_no_cp = y_cp(N_cp + 1 : end, :);

        % Unitary 256-point FFT (256 x N_ofdm)
        Y_freq  = (1 / sqrt(N_fft)) * fft(y_no_cp, N_fft, 1);

        % Channel Inversion (1-Tap Frequency-Domain Equalizer)
        if strcmp(ch_type, 'flat')
            Y_eq = Y_freq ./ h;
        else
            Y_eq = Y_freq ./ H;
        end

        % Demapper (Hard Decision)
        rx_int_bits = demap_symbols(Y_eq, mod_type, a_16qam);

        % De-interleaver
        rx_coded_bits = block_deinterleave(rx_int_bits, R_int, C_int);

        % Decoder (Majority Voting for Rate 1/5 Repetition Code)
        if use_coding
            rx_useful = rx_coded_bits(1 : N_info * rep, :);
            rx_blocks = reshape(rx_useful, rep, N_info, N_ofdm);
            data_hat  = reshape(sum(rx_blocks, 1) >= ceil(rep / 2), N_info, N_ofdm);
        else
            data_hat  = rx_coded_bits;
        end

        % BER Calculation
        BER(k) = sum(data_hat(:) ~= data_bits(:)) / numel(data_bits);
    end
end

function bits_out = block_interleave(bits_in, R, C)
    % Matrix Interleaver: write row-by-row (R x C), read column-by-column
    N_ofdm   = size(bits_in, 2);
    mat      = reshape(bits_in, C, R, N_ofdm);
    mat      = permute(mat, [2 1 3]);
    bits_out = reshape(mat, R * C, N_ofdm);
end

function bits_out = block_deinterleave(bits_in, R, C)
    % Matrix De-interleaver: write column-by-column (R x C), read row-by-row
    N_ofdm   = size(bits_in, 2);
    mat      = reshape(bits_in, R, C, N_ofdm);
    mat      = permute(mat, [2 1 3]);
    bits_out = reshape(mat, R * C, N_ofdm);
end

function X = map_symbols(bits, mod_type, a_16qam)
    % Gray-coded BPSK & 16-QAM mappers (matching Phase 1 & Phase 2)
    [N_bits_sym, N_ofdm] = size(bits);
    if strcmp(mod_type, 'BPSK')
        X = 2 * bits - 1;
    else
        N_fft   = N_bits_sym / 4;
        b       = reshape(bits, 4, []);
        pam_map = [-3, -1, 3, 1];       % 00->-3, 01->-1, 10->+3, 11->+1
        idx_I   = b(1,:)*2 + b(2,:) + 1;
        idx_Q   = b(3,:)*2 + b(4,:) + 1;
        s_I     = a_16qam * pam_map(idx_I);
        s_Q     = a_16qam * pam_map(idx_Q);
        X       = reshape(s_I + 1j * s_Q, N_fft, N_ofdm);
    end
end

function bits_hat = demap_symbols(Y_eq, mod_type, a_16qam)
    % Hard-decision demappers (matching Phase 1 & Phase 2)
    [N_fft, N_ofdm] = size(Y_eq);
    if strcmp(mod_type, 'BPSK')
        bits_hat = (real(Y_eq) > 0);
    else
        r_vec    = Y_eq(:).';
        r_I      = real(r_vec);
        r_Q      = imag(r_vec);
        b_hat    = [r_I > 0; abs(r_I / a_16qam) < 2; ...
                    r_Q > 0; abs(r_Q / a_16qam) < 2];
        bits_hat = reshape(b_hat, 4 * N_fft, N_ofdm);
    end
end
