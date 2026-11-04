%% ========================================================================
%  USER PARAMETERS & INITIALIZATION
% ========================================================================
OSR = 256;
Fb = 1e3;
Fs = 2*OSR * Fb;

% Load DSM output
v = importdata("ctdsmout2.mat");
%%

% Decimation settings
Nsinc = 32;        % CIC decimation factor
Nsec  = 4;         % CIC sections
Nd    = 1;         % CIC differential delay
Npoints = 4096;

% Input vector
% v = v_sim;     % <--- your input bitstream


%% ========================================================================
%  CIC DECIMATOR (MULTIRATE)
% ========================================================================
cicDec = dsp.CICDecimator( ...
            'DecimationFactor', Nsinc, ...
            'NumSections',      Nsec, ...
            'DifferentialDelay',Nd);

% Apply CIC
v_cic = cicDec(v);

% CIC unity-gain normalization at DC
cic_dc_gain = (Nsinc * Nd)^Nsec;       % e.g. 32^4 = 1,048,576
v_cic = v_cic / cic_dc_gain;

% New sampling rate
Fs_sinc = Fs/Nsinc;

%% ========================================================================
%  SNDR AFTER CIC (BEFORE FIR COMPENSATION)
% ========================================================================

ds_cic = v_cic;                 % CIC-only output
Fs_stage_cic = Fs / Nsinc;      % sampling rate after CIC
tone_freq = Fb;

[SNDR_cic, ENOB_cic, peak_cic, P1_cic, fv_cic] = ...
    sndr_enob_stage(ds_cic, Fs_stage_cic, OSR, tone_freq);

fprintf('\nStage 0 (CIC Only): Peak = %.3f Hz, SNDR = %.2f dB, ENOB = %.2f bits\n', ...
        peak_cic, SNDR_cic, ENOB_cic);



%% ========================================================================
%  DESIGN CIC COMPENSATION FILTER USING FIR2()
% ========================================================================

FIR_Order = 63 ;                % You can tune this 
Fp       = 0.3;               % Normalized passband edge used earlier (0–1)
Num_FIR_Design_Freq_Points = 5 * FIR_Order;

% Normalized frequency vector (0 → 1)
FIR_Freq_Vector = linspace(0, 1, Num_FIR_Design_Freq_Points);

% CIC parameters
R = Nsinc;     % Decimation factor
M = Nsec;      % Number of stages
N = Nd;        % Differential delay

% Create frequency vector over passband
max_index = round(Num_FIR_Design_Freq_Points * Fp);
CIC_Freq_vector = (0:max_index) / Num_FIR_Design_Freq_Points;   % normalized (0→1)
CIC_Freq_vector = CIC_Freq_vector / R;                          % multirate mapping

% Inverse CIC magnitude response
Inverse_CIC = 1 ./ ((1/(R*N)^M) .* ...
               (sin(pi * CIC_Freq_vector * R * N) ./ ...
                sin(pi * CIC_Freq_vector * N)).^M);

% Boundary conditions (avoid NaN/Inf)
Inverse_CIC(1) = 1; 
Inverse_CIC(end) = 0;

% Build complete magnitude vector for fir2
Inverse_CIC_full = zeros(1, Num_FIR_Design_Freq_Points);
Inverse_CIC_full(1:length(Inverse_CIC)) = Inverse_CIC;

% Compute FIR compensation coefficients
FIR_Coeffs = fir2(FIR_Order, FIR_Freq_Vector, Inverse_CIC_full, ...
                  chebwin(FIR_Order+1, 50));

% Apply compensation filter
v_comp = filter(FIR_Coeffs, 1, v_cic);

[Hfir, wf] = freqz(FIR_Coeffs, 1, 2048, Fs_sinc);
hold on;
plot(wf, 20*log10(abs(Hfir)));


% ---------- SNDR CALCULATION FOR CIC + FIR COMPENSATED OUTPUT ----------
ds1 = v_comp;                     % signal after CIC + FIR
Fs_stage1 = Fs / Nsinc;           % sampling rate after CIC
tone_freq = Fb;                   % your original input test tone (1 kHz)

[SNDR_s1, ENOB_s1, peak_s1, P1_s1, fv_s1] = ...
      sndr_enob_stage(ds1, Fs_stage1, OSR, tone_freq);

fprintf('\nStage 1 (CIC(%d) + FIR Compensation): Peak = %.3f Hz, SNDR = %.2f dB, ENOB = %.2f bits\n', ...
        Nsinc, peak_s1, SNDR_s1, ENOB_s1);

%% ========================================================================
%  DESIGN HALF-BAND FILTER (FINAL DECIMATION STAGE)
% ========================================================================
Fp  = 1e3;          % passband edge (1 kHz)
Fh  = Fs_sinc/4;    % half-band filter cutoff
TW  = (Fh - Fp)/Fh; % normalized transition width
N   = 30;           % filter order

HB = designHalfbandFIR(FilterOrder=N, ...
                       TransitionWidth=TW, ...
                       Passband="lowpass", ...
                       DesignMethod="equiripple");

% Frequency response (optional check)
[Hhb2, whb2] = freqz(HB, 1, 2048, Fs_sinc);

%% ========================================================================
%  APPLY HALF-BAND FILTER
% ========================================================================
v_hb = filter(HB, 1, v_comp);

% Decimated-by-2 output (half-band decimator)
v_hb_dec = v_hb(1:2:end);

% New sampling rate after half-band decimation
Fs_stage2 = Fs_sinc / 2;

%% ========================================================================
%  SNDR AFTER HALF-BAND FILTER
% ========================================================================

ds2 = v_hb_dec;
tone_freq = Fb;   % 1 kHz test tone

[SNDR_s2, ENOB_s2, peak_s2, P1_s2, fv_s2] = ...
    sndr_enob_stage(ds2, Fs_stage2, OSR, tone_freq);

fprintf('\nStage 2 (Half-band Decimator): Peak = %.3f Hz, SNDR = %.2f dB, ENOB = %.2f bits\n', ...
        peak_s2, SNDR_s2, ENOB_s2);

%% ================================================================
%  SEMILOG MAGNITUDE PLOT: CIC, FIR, COMBINED
% ================================================================

Npts = 4096;

% CIC Response
[Hcic, wc] = freqz(cicDec, Npts, Fs_sinc);

% FIR Compensation Response
[Hfir, wf] = freqz(FIR_Coeffs, 1, Npts, Fs_sinc);

% Combined Response = CIC × FIR
Htotal = Hcic .* Hfir;

figure;
semilogx(wc, 20*log10(abs(Hcic/cic_dc_gain)), 'LineWidth', 1.2); hold on;
semilogx(wf, 20*log10(abs(Hfir)), 'k','LineWidth', 1.2);
semilogx(wf, 20*log10(abs(Htotal/cic_dc_gain)), 'LineWidth', 1.2);

grid on;
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title('CIC Droop Compensation — Semilogarithmic Plot');

legend('CIC Response', 'FIR Compensation', 'CIC × FIR (Combined)', ...
       'Location', 'Best');