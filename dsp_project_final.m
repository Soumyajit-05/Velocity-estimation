clc;
clear;
close all;

%% -------------------- LOAD AUDIO --------------------
[file,path] = uigetfile('*.wav');
[x,fs] = audioread(fullfile(path,file));
x = x(:,1);   % Use mono channel

t = (0:length(x)-1)/fs;

figure;
plot(t,x);
title('Time Domain Signal');
xlabel('Time (s)');
ylabel('Amplitude');

%% -------------------- ORIGINAL SPECTROGRAM --------------------
figure;
spectrogram(x,1024,512,2048,fs,'yaxis');
title('Original Spectrogram');

%% -------------------- BANDPASS FILTER --------------------
f_center = 900;      
bandwidth = 50;     

[b,a] = butter(4, [(f_center-bandwidth)/(fs/2) ...
                   (f_center+bandwidth)/(fs/2)], 'bandpass');

x_filtered = filtfilt(b,a,x);

figure;
spectrogram(x_filtered,1024,512,2048,fs,'yaxis');
title('Filtered Spectrogram');

%% -------------------- FULL FFT --------------------
N_full = 16384;
X_full = fft(x_filtered, N_full);
mag_full = abs(X_full);
f_full = (0:N_full-1)*(fs/N_full);

%% -------------------- STFT PARAMETERS --------------------
window_size = 2048;
hop = 512;
nfft = 8192;

num_frames = floor((length(x_filtered)-window_size)/hop);
freq_track = zeros(1,num_frames);

%% -------------------- FREQUENCY TRACKING --------------------
for i = 1:num_frames
    
    segment = x_filtered((i-1)*hop+1:(i-1)*hop+window_size);
    segment = segment .* hamming(window_size);
    
    X = fft(segment, nfft);
    mag = abs(X);
    
    f = (0:nfft-1)*(fs/nfft);
    
    [~, idx] = max(mag(1:nfft/2));
    
    % Quadratic Peak Interpolation
    if idx > 1 && idx < nfft/2
        alpha = mag(idx-1);
        beta  = mag(idx);
        gamma = mag(idx+1);
        
        p = 0.5*(alpha - gamma)/(alpha - 2*beta + gamma);
        idx_refined = idx + p;
    else
        idx_refined = idx;
    end
    
    freq_track(i) = f(round(idx_refined));
end

%% -------------------- SMOOTH --------------------
freq_track_smooth = movmean(freq_track,5);
time_axis = (0:num_frames-1)*hop/fs;

%% -------------------- MAX & MIN --------------------
[f_max, idx_peak] = max(freq_track_smooth);
f_min = min(freq_track_smooth);

disp(['Maximum Observed Frequency: ', num2str(f_max), ' Hz'])
disp(['Minimum Observed Frequency: ', num2str(f_min), ' Hz'])

%% -------------------- OLD VELOCITY (SYMMETRIC METHOD) --------------------
v_sound = 343;

f_center_est_old = (f_max + f_min)/2;
delta_f = (f_max - f_min)/2;

v_est = (delta_f / f_center_est_old) * v_sound;

disp(['Estimated Velocity: ', num2str(v_est), ' m/s'])

%% -------------------- NEW METHOD (APPROACH & DEPARTURE) --------------------
N = length(freq_track_smooth);
portion = round(0.1*N);

f_start = mean(freq_track_smooth(1:portion));
f_end   = mean(freq_track_smooth(end-portion:end));

f0_est = (f_start + f_end)/2;

% Approach velocity
v_approach = ((f_max - f0_est)/f0_est) * v_sound;

% Departure velocity
f_min_after = min(freq_track_smooth(idx_peak:end));
v_depart = ((f0_est - f_min_after)/f0_est) * v_sound;

disp(['Estimated Emitted Frequency: ', num2str(f0_est), ' Hz'])
disp(['Approach Velocity: ', num2str(v_approach), ' m/s'])
disp(['Departure Velocity: ', num2str(v_depart), ' m/s'])

%% -------------------- PLOTS --------------------
figure;

subplot(2,1,1)
plot(time_axis, freq_track_smooth);
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title('Doppler Frequency Tracking');
grid on;

subplot(2,1,2)
plot(f_full(1:N_full/2), mag_full(1:N_full/2));
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Full FFT Spectrum of Filtered Signal');
grid on;