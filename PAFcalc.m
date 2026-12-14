function PAFcalc(data_repaired,subID,saveDIR,NameVal)
%%  Calculate peak alpha frequency (PAF) from cleaned EEG data.
%   NB:Current implementation only uses center of gravity for PAF calculation.
%   Other methods to be added in the future.
arguments
    data_repaired %Fieldtrip-style data structure from completed EEG preprocessing (see jdh_quickproc.m).
    subID % Subject ID for saving output file. 
    saveDIR  %   Directory for saving output file. 
    NameVal.alphaRange = [8 12];  % Frequency band limits for calculating Alpha. Some studies prefer the narrower 9-11 Hz
    NameVal.ROI = {'all'} % List of EEG channels on which PAF is calculated and averaged. Default is all available channels. 
end
%%  FFT
%   Get power in frequency space via spectral analysis (fast fourier transform).
cfg = [];
cfg.method = 'mtmfft';
cfg.taper = 'hanning';
cfg.foi = [2:.2:50]; %  Frequency resolution. 
cfg.keeptrials = 'yes';
data_freq = ft_freqanalysis(cfg,data_repaired);

%%  Debug check
% cfg = [];
% ft_multiplotER(cfg,data_freq);

%%  Get PAF
%   Get Center of Gravity
alphaRange = NameVal.alphaRange; % Frequency range to use in Hz (inclusive).
freqIdx = find(data_freq.freq>=alphaRange(1) & data_freq.freq <= alphaRange(2)); %  Index for frequencies of interest.

%   Get CoG at each epoch
for t = 1:size(data_freq.powspctrm,1) %    for every trial (window)
    [amp,FA] = deal([]);
    amp = squeeze(data_freq.powspctrm(t,:,freqIdx)); %   Amplitudes
    FA = amp .* data_freq.freq(freqIdx);             %   Amplitude * Frequencies.
    epochCoG(t,:) = sum(FA,2) ./ sum(amp,2);         %   Center of Gravity calculation.
end

%   Average across Epochs
CoG = mean(epochCoG);

%   Index channels of interest
if contains('all',NameVal.ROI)
    chanIdx = ones(size(CoG));% Take all electrodes...
else
    [~, chanIdx] = ismember(NameVal.ROI,data_freq.label); % ...or only requested electrodes
end

%   Average across channels
meanPAF = nanmean(CoG(chanIdx)); 
disp(['Does PAF = ', num2str(meanPAF), ' look correct?']);

%% Check with frequency spectra
%   Mostly for debugging...check how well CoG PAF alligns with overall
%   eeg spectrum (won't necessarily align to the peak, but shouldn't be
%   very far off).
cfg = [];
cfg.title = ['Does PAF = ', num2str(meanPAF),' look correct?'];
%cfg.channel = sensorimotor;
cfg.xlim = [7 13]
ft_singleplotER(cfg,data_freq);
xline(meanPAF)

%%  Save and say output.
save([saveDIR,subID,'_PAF.mat'],'CoG','data_freq','meanPAF');
disp([subID,' PAF = ', num2str(meanPAF)]);
end