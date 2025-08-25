
% Parameters
start_frequency = 1.5e6;   % Starting frequency in Hz
end_frequency = 4.5e6;     % Ending frequency in Hz
pulse_duration = 10e-6;    % Pulse duration in seconds
sampling_rate = 20e6;      % Sampling rate in Hz
amplitude = 1;             % Amplitude of the chirp signal

% Time vector
t = linspace(0, pulse_duration, pulse_duration * sampling_rate);

% Chirp rate
B = (end_frequency - start_frequency) / pulse_duration;

% Generate linear chirp signal as a sine function
linear_chirp = amplitude * sin(2 * pi * (start_frequency * t + (B / 2) * t.^2));


correlation_time_delay = zeros(21,1); % Time delay measured through correlation method of the clean data.

endpoint_time_delay = zeros(21,1); % Time delay measured through endpoint detection method of the clean data.

for i=1:21
    x=rf_data(:,i); % The reflected signal of the ith experiment out of 21

    r=xcorr(x,linear_chirp); 
    [max_value, max_index] = max(r); % we will get a max where the signal x matches with the shifted chrip signal

    correlation_time_delay(i,1)=max_index-500; % The indeces are varying from 0 to 1000  where before 500 we hav ahead shift and after 500 a dealay shift.

    [peaks_values, peaks_indices] = findpeaks(abs(x)); % Finding all the local maxima points and there indeces of abs(x)

    first_index_above_threshold = find(peaks_values > 0.005, 1); % By the prev peak_values we can estimate the clean noise of the reflected signal x and find the index which is grater than this cutoff.

    endpoint_time_delay(i,1)=peaks_indices(first_index_above_threshold);
end


correlation_time_delay_n = zeros(21,1); % Time delay measured through correlation method of the noisy data.
endpoint_time_delay_n = zeros(21,1);   % Time delay measured through endpoint detection method of the noisy data.
for i=1:21
    x=rf_data(:,i);

    SNR_dB = 15;

    % Compute signal power
    signal_power = mean(x.^2);

    % Calculate noise power based on SNR
    noise_power = signal_power / (10^(SNR_dB / 10));

    % Generate Gaussian noise
    noise = sqrt(noise_power) * randn(size(x));

    t=sqrt(noise_power);

    % Add noise to the signal
    x_noisy = x + noise;

    r=xcorr(x_noisy,linear_chirp);
    [max_value, max_index] = max(r); 
    correlation_time_delay_n(i,1)=max_index-500;

    [peaks_values, peaks_indices] = findpeaks(abs(x_noisy));
    % Note  t = sqrt(noise_power).
    first_index_above_threshold = find(peaks_values > 0.005+3*t, 1);% As we know for a Gaussian dist P(value<3) = 0.9987 so its most likely that the max(noise) = 0.005 (of clean noise) + 3* t
    endpoint_time_delay_n(i,1)=peaks_indices(first_index_above_threshold);
end


f_correlation_time_delay_n = zeros(21,1); % Time delay measured through correlation method on the filtered data for a noisy signal.
f_endpoint_time_delay_n = zeros(21,1);  % Time delay measured through endpoint detection method on the filtered data for a noisy signal.
for i=1:21
    x=rf_data(:,i);

    SNR_dB = 15;

    % Compute signal power
    signal_power = mean(x.^2);

    % Calculate noise power based on SNR
    noise_power = signal_power / (10^(SNR_dB / 10));

    % Generate Gaussian noise
    noise = sqrt(noise_power) * randn(size(x));

    t=sqrt(noise_power);

    % Add noise to the signal
    x_noisy = x + noise;

    % Band range in the normalized frequency domain will be 
    % [ f(starting freq)/(f(sampling freq)/2) , f(ending freq)/(f(sampling freq)/2)]
    % which is [0.15,0.45].
    b = fir1(100, [0.15,0.45], 'bandpass'); % A bandpass filter which allows these freq to pass

    x_filtered = filtfilt(b, 1, x_noisy); % we are using filtfilt so it would filter twice and get rid of the linear phase delay of this band pass filter.

    r=xcorr(x_filtered,linear_chirp);
    [max_value, max_index] = max(r);
    f_correlation_time_delay_n(i,1)=max_index-500;

    [peaks_values, peaks_indices] = findpeaks(abs(x_filtered));
    % Note t = sqrt(noise_power)
    first_index_above_threshold = find(peaks_values > 0.005+2.5*t, 1); % As the noise of some freq's are eliminated we can say that cutoff value for noise decreases.
    f_endpoint_time_delay_n(i,1)=peaks_indices(first_index_above_threshold);
end


% distance d = 150 + 1500* (time delay/2)

% after converting everything into its appropriate dimensions we get
% d(mm) = 150 + 0.0375*(no of samples delayed)

d = 150 + 0.0375*correlation_time_delay; % These distance are at the time given in the time stamp matrix.

plot(timestamp, d);
xlabel('Time');
ylabel('Distance in mm');
title('Estimated distance through correlation process');


d_n = 150 + 0.0375*correlation_time_delay_n; % These distance are at the time given in the time stamp matrix.

plot(timestamp, d_n);
xlabel('Time');
ylabel('Distance in mm');
title('Estimated distance through correlation process with noise');

d_endpoint = 150 + 0.0375*endpoint_time_delay; % These distance are at the time given in the time stamp matrix.

plot(timestamp, d_endpoint);
xlabel('Time');
ylabel('Distance in mm');
title('Estimated distance through endpoint detection');

d_n_endpoint = 150 + 0.0375*endpoint_time_delay_n; % These distance are at the time given in the time stamp matrix.

plot(timestamp, d_n_endpoint);
xlabel('Time');
ylabel('Distance in mm');
title('Estimated distance through endpoint detection with noise');

f_d = 150 + 0.0375*f_correlation_time_delay_n; % These distance are at the time given in the time stamp matrix.

plot(timestamp, f_d);
xlabel('Time');
ylabel('Distance in mm');
title('Estimated distance through correlation process of a filtered signal');

f_d_endpoint = 150 + 0.0375*f_endpoint_time_delay_n; % These distance are at the time given in the time stamp matrix.

plot(timestamp, f_d_endpoint);
xlabel('Time');
ylabel('Distance in mm');
title('Estimated distance through endpoint detection of a filtered signal');



% Calculating the finite difference of position with respect to time to get an approximate velocity
dt = diff(timestamp); % Calculate time increments
dd = diff(d); % Calculate position increments
velocity = dd ./ dt; % Calculate velocity (approximate)

% Plot the velocity vector against time
plot(timestamp(1:end-1), velocity);
xlabel('Time');
ylabel('Velocity in mm/s');
title('Approximate Velocity by using correlation process for clean data vs. Time');

dt = diff(timestamp); % Calculate time increments
dd_n = diff(d_n); % Calculate position increments
velocity2 = dd_n ./ dt; % Calculate velocity (approximate)

dt = diff(timestamp); % Calculate time increments
dd_end = diff(d_endpoint); % Calculate position increments
velocity3 = dd_end ./ dt; % Calculate velocity (approximate)

dt = diff(timestamp); % Calculate time increments
dd_n_end = diff(d_n_endpoint); % Calculate position increments
velocity4 = dd_n_end ./ dt; % Calculate velocity (approximate)

dt = diff(timestamp); % Calculate time increments
dd_f = diff(f_d); % Calculate position increments
velocity5 = dd_f./ dt; % Calculate velocity (approximate)

dt = diff(timestamp); % Calculate time increments
dd_f_end = diff(f_d_endpoint); % Calculate position increments
velocity6 = dd_f_end./ dt; % Calculate velocity (approximate)


    


