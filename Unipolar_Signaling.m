A = 4;  % Amplitude level for Polar RZ signaling
Nb = 100;   % Number of bits in each waveform
Nwave = 500;    % Number of waveforms in the ensemble
samples_per_bit = 7;    % Number of DAC samples representing one bit
Total_samples = Nb * samples_per_bit;
ensemble = zeros(Total_samples, Nwave);   % Preallocate matrix to store all generated waveforms

% RZ Pulse setup: Half-bit high/low, half-bit zero
samples_pulse = 4; 
samples_zero = samples_per_bit - samples_pulse;

for k = 1:Nwave
    Data = randi([0 1], 1, Nb);  % Generate random binary data (0 or 1)
    Tx = (2*Data - 1) * A;  % Map bits to Polar levels (+A or -A)
    
    % RZ formatting: First part holds the amplitude, second part is zero
    Tx_pulse = [repmat(Tx, samples_pulse, 1); zeros(samples_zero, Nb)];
    Tx_out = reshape(Tx_pulse, [], 1);   % Convert matrix into one long column vector
    
    shift = randi([0 samples_per_bit-1]); % Apply a random time shift for stationarity
    Tx_out = circshift(Tx_out, shift);
    
    ensemble(:,k) = Tx_out; % Store waveform in ensemble matrix
end

% Plot first 5 generated waveforms
for k = 1:5
    figure;
    plot(ensemble(:,k), 'LineWidth', 1.5);
    title(['Polar RZ Waveform #' num2str(k)]);
    xlabel('Sample Index');
    ylabel('Amplitude');
    ylim([-6 6]); % Adjusted ylim since amplitude is 4
    grid on;
end

% Compute Statistical Mean
mean_stat = my_mean(ensemble, 2);
figure;
plot(mean_stat, 'LineWidth', 2);
title('Statistical Mean of Polar RZ Process');
xlabel('Sample Index');
ylabel('Mean Value');
ylim([-5 5]);
grid on;

% Compute Ensemble Autocorrelation
Rx = 0;
for k = 1:500
    x = ensemble(:,k);
    [Rk,~] = my_autocorr(x'); % Autocorrelation of this waveform
    Rx = Rx + Rk;   % Add to ensemble sum
end
Rx = Rx / 500;  % Average autocorrelation over all waveforms
lags = -(length(x)-1):(length(x)-1);    % Generate lag values

figure;
plot(lags, Rx, 'LineWidth', 2);
title('Ensemble Autocorrelation (Polar RZ)');
xlabel('Lag');
ylabel('R_x(\tau)');
ylim([-5 20]);
grid on;

% Time Mean for Individual Waveforms
x = ensemble(:,1);  % Select waveform #1
time_mean1 = my_mean(x,1);
x = ensemble(:,2);  % Select waveform #2
time_mean2 = my_mean(x,1);

% Time Autocorrelation for One Waveform
[R_time,lags] = my_autocorr(x');
figure;
plot(lags, R_time, 'LineWidth', 2);
title('Time Autocorrelation (One Waveform) (Polar RZ)');
xlabel('Lag');
ylabel('R_x(\tau)');
ylim([-5 20]);
grid on;

% Power Spectral Density
N = length(Rx); % Length of autocorrelation sequence
Fs = 100;   % Sampling frequency of DAC
S = fftshift(fft(Rx));  % Compute Fourier Transform of autocorrelation
f = (-N/2:N/2-1)*(Fs/N);
figure;
plot(f, abs(S), 'LineWidth', 2);
title('Power Spectral Density using Wiener-Khinchin (Polar RZ)');
xlabel('Frequency (Hz)');
ylabel('PSD');
grid on;
%% MEAN Function %%
function m = my_mean(X, dim)

[rows, cols] = size(X);

if dim == 1        % mean of columns
    
    m = zeros(1,cols);
    
    for j = 1:cols
        sum_val = 0;
        for i = 1:rows
            sum_val = sum_val + X(i,j);
        end
        m(j) = sum_val / rows;
    end

elseif dim == 2    % mean of rows
    
    m = zeros(rows,1);
    
    for i = 1:rows
        sum_val = 0;
        for j = 1:cols
            sum_val = sum_val + X(i,j);
        end
        m(i) = sum_val / cols;
    end

else
    error('Dimension must be 1 (columns) or 2 (rows)')
end

end

%% autocorrelation Function %%
function [r, lags] = my_autocorr(x)
    N = length(x);
    lags = -(N-1):(N-1);
    r = zeros(1, 2*N-1);

    for k = -(N-1):(N-1)
        sum_val = 0;
        for n = 1:N
            if (n+k >= 1) && (n+k <= N)
                sum_val = sum_val + x(n) * x(n+k);
            end
        end
        r(k + N) = sum_val/N;
    end
end