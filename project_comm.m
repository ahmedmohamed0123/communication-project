%% Before Modulation for signals (  input Message)
%% it is requirement here to only send 2 audio signals and calculate fs dor each and draw fft for each audio
[channel_1,FS1] = audioread('Short_BBCArabic2.wav');%% load channel_1 from folder and calc sampling frequency
[channel_2,FS2] = audioread('Short_FM9090.wav'); %% load channel_2 from folder and calc sampling frequency
%% convert from stereo to mono signal ( add the left and right part )
channel_1=channel_1(:,1) + channel_1(:,2); 
channel_2=channel_2(:,1) + channel_2(:,2);
FS = max(FS1, FS2);     % choose highest sampling rate
channel_1 = resample(channel_1, FS, FS1);
channel_2 = resample(channel_2, FS, FS2);
%% padding signal to the same length (max length ) in this step we only give the shortest signals zero in the last length(difference between its length and max length) to make its length as the max length
max_len = max([length(channel_1),length(channel_2)]);
channel_1=[channel_1;zeros(max_len-length(channel_1),1)];
channel_2=[channel_2;zeros(max_len-length(channel_2),1)];
%% do fast fourier transform for each signal and shift it to left and right for half of its length
N = max_len;
channel_1_fft = fft(channel_1);
channel_2_fft = fft(channel_2);
f = (-N/2:N/2-1) * (FS/N);
%% plot fourier transform for two signals
figure;
subplot(2,1,1);
plot(f, abs(fftshift(channel_1_fft)));
xlabel("Frequency (Hz)");
ylabel("Spectrum of Channel 1");
title("FFT of Channel 1");
subplot(2,1,2);
plot(f, abs(fftshift(channel_2_fft)));
xlabel("Frequency (Hz)");
ylabel("Spectrum of Channel 2");
title("FFT of Channel 2");
%% Amplitude modulation for each signal
n=[0 1]; %% array to index two signals 
fn=100e3; 
delta_f=55e3;
FS_new=10*FS; %% to avoid alising (FS>=2*Fc) before modulation
% Interpolate signals to new sampling rate
chnnel_1_after_interpolation=interp(channel_1,10);
chnnel_2_after_interpolation=interp(channel_2,10);
%% carrier frequencies for each signal
f0=fn + n(1) * delta_f; %% carrier frequency for channel 1
f1=fn + n(2) * delta_f; %% carrier frequency for channel 2
%% time vector
Ts1=1/FS_new;
Ts2=1/FS_new;
N1=length(chnnel_1_after_interpolation);
N2=length(chnnel_2_after_interpolation);
t1=(0:N1-1)' *Ts1;
t2=(0:N2-1)' *Ts2;
%% carrier signal
carrier_0=cos(2*pi*f0*t1);
carrier_1=cos(2*pi*f1*t2);
%% DSB_SC modulated signals
channel_1_modulated= chnnel_1_after_interpolation .*carrier_0;
channel_2_modulated= chnnel_2_after_interpolation .*carrier_1;
FDM_total = channel_1_modulated + channel_2_modulated;

%% plot signals after modulation
NF=length(FDM_total);
f_mod=(-NF/2:NF/2-1)*FS_new/NF;

FFt_channel1_modulated=fftshift(fft(channel_1_modulated));
FFt_channel2_modulated=fftshift(fft(channel_2_modulated));
FFt_FDM_modulated=fftshift(fft(FDM_total));
figure;
subplot(4,1,1);
plot(f_mod,abs(FFt_channel1_modulated));
xlabel('Frequency (HZ)');
ylabel(' Channel_1 after modulation');
subplot(4,1,2);
plot(f_mod,abs(FFt_channel2_modulated));
xlabel('Frequency (HZ)');
ylabel(' Channel_2 after modulation');
subplot(4,1,4);
plot(f_mod,abs(FFt_FDM_modulated));
xlabel('Frequency (HZ)');
ylabel(' Channel_1 and channel_2  after modulation');
%% Rf stage

Fc_rf=f0; %% center frequency of Band pass for channel 1
BW_rf=20e3; %% Rf band width of channel1
%% Filter of 8th oreder to make it more sharp
Rf_filter=designfilt('bandpassiir','FilterOrder',8,'HalfPowerFrequency1',Fc_rf-BW_rf/2,'HalfPowerFrequency2',Fc_rf+BW_rf/2,'SampleRate',FS_new);
Rf_out=filter(Rf_filter,FDM_total);%% apply filter to transmitted signal
N_RF=length(Rf_out);
F_Rf=(-N_RF/2:N_RF/2-1)*(FS_new/N_RF);
Rf_fft=fftshift(fft(Rf_out));
figure;
plot(F_Rf,abs(Rf_fft));
xlabel('Frequency (Hz)');
ylabel('Channel1 after Rf_stage');
title('RF Stage Output Spectrum (Filtered)');
grid on;

%%Rf_out=FDM_total; %% incase of Removing Rf_stage
%% the oscillator 
f_if=27.5e3;
carrier_image=cos(2*pi*(f0+f_if)*t1); %%carrier_image=cos(2*pi*(f0+f_if+1e3)*t1); or carrier_image=cos(2*pi*(f0+f_if+0.1e3)*t1); for oscillator offset
oscialltor_out=Rf_out.*carrier_image;
N_osc=length(oscialltor_out);
F_osc=(-N_osc/2:N_osc/2-1)*(FS_new/N_osc);
oscialltor_out_fft=fftshift(fft(oscialltor_out));
figure;
plot(F_osc,abs(oscialltor_out_fft));
xlabel('Frequency (Hz)');
ylabel('Channel 1 after oscillator_stage');
title('Oscillator Stage Output Spectrum (Filtered)');
grid on;
%% IF_stage 
Fc_if=f_if; %% center frequency of Band pass for channel 1
BW_if=20e3; %% Rf band width of channel1
%% Filter of 8th oreder to make it more sharp
If_filter=designfilt('bandpassiir','FilterOrder',8,'HalfPowerFrequency1',Fc_if-BW_if/2,'HalfPowerFrequency2',Fc_if+BW_if/2,'SampleRate',FS_new);
If_out=filter(If_filter,oscialltor_out);%% apply filter to transmitted signal
N_IF=length(If_out);
F_If=(-N_IF/2:N_IF/2-1)*(FS_new/N_IF);
If_fft=fftshift(fft(If_out));
figure;
plot(F_If,abs(If_fft));
xlabel('Frequency (Hz)');
ylabel('Channel1 after If_stage');
title('IF Stage Output Spectrum (Filtered)');
grid on;
%% Base band detection(Demodulation)
Base_band_carrier=cos(2*pi*f_if*t1);
Base_band_signal=If_out.*Base_band_carrier;
N_bb_aftermixer=length(Base_band_signal);
F_bb_aftermixer=(-N_bb_aftermixer/2:N_bb_aftermixer/2-1)*(FS_new/N_bb_aftermixer);
Base_band_fft_aftermixer=fftshift(fft(Base_band_signal));
figure;
plot(F_bb_aftermixer,abs(Base_band_fft_aftermixer));
xlabel('Frequency (Hz)');
ylabel('Channel 1 after Base band _stage Before LPF');
title('Base band Stage Output Spectrum (Filtered) Before LPF');
grid on;
%% Apply low pass filter to pass only base band spectrum
Base_band_filter=designfilt('lowpassiir','FilterOrder',8,'HalfPowerFrequency',10e3,'SampleRate',FS_new);
Base_band_filtered=filter(Base_band_filter,Base_band_signal);
Base_band_down_sample=decimate(Base_band_filtered,10); %% to return to actual sample rate for channel1 before modulation
Base_band_out=Base_band_down_sample.*4;%% Due to multiplication in cos in the last stages , amplitude of signal will decrease so , we should copmenate this reduction by multiplying *4(we should nultiply *16 but this may lead to increase noise in signal).
sound(Base_band_out,FS);
N_bb=length(Base_band_out);
F_bb=(-N_bb/2:N_bb/2-1)*(FS_new/N_bb);
Base_band_fft=fftshift(fft(Base_band_out));
figure;
plot(F_bb,abs(Base_band_fft));
xlabel('Frequency (Hz)');
ylabel('Channel1 after Base band _stage after LPF');
title('Base band Stage Output Spectrum (Filtered) after LPF');
grid on;









