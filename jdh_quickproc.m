function jdh_quickproc(eegFile,NameVal)
%%   Quick preprocessing tool designed for resting state EEG data. 
%   Given raw eeg data, performs basic preprocessing steps and saves clean
%   data in current directory.
%   Steps included: Filter, Channel/Epoch rejection, ICA & ICA rejection, channel repair, rereference, save as
%   subID_preprocessed.mat
arguments
    eegFile %Fullpath to raw EEG file (usually .eeg or .bdf). 
    NameVal.subID = datenum(datetime); %    Optional ID for saved output file, defaults to date/time string. 
    NameVal.ROI = {'all'}; %    Electrodes to average across for PAF, e.g., {'Cz','C3','C4'}, not yet implemented
    NameVal.hpf = 4;  % Filter options: high-pass frequency(Hz).
    NameVal.lpf = 40; % Filter options: Low-pass frequency (Hz).
    NameVal.sf = [];  % Set target sample rate if downsampling required. Otherwise skips downsampling.
    NameVal.events = {}; % Markers values for beginning and end of resting state, if needed, e.g. {'Start/End'};
end
%
%%   Add Paths
%   Change to add path to fieldtrip. My preference is saving the folder to a config
%   file in the userpath to load consistently along with other parameters.
 
% load([userpath,'/PAC_config.mat'],'fieldtripFolder');
 % addpath(fieldtripFolder)
 % %rmpath(fileparts(which('runica'))); %   Remove path to EEGLAB's runica...
 % addpath([fieldtripFolder,'/external/eeglab/'])
 
%%  Define trials if requested
%   Assumes 1 continuous trial with  the first event being start, and the
%   last event being end. 

%   Only if events are inputted:
if ~isempty(NameVal.events)
    eve = ft_read_event(eegFile); %    Get triggers from file.
    myEvents = find(strcmp({eve.value},NameVal.events)); %  Match events to input.
    trl = zeros(1,3);
    %   Loop through events and find timestamps.
    for f = 1:length(myEvents)
        trl(f) = eve(myEvents(f)).sample;
    end
end
 if trl(2) == 0; trl(2) = inf; end % Replace missing end marker with end of recording if necessary. 
 
 %% Load data

cfg = [];
cfg.dataset = eegFile;
cfg.continuous = 'yes';
if exist('trl')
    cfg.trl = trl;
end
data_raw = ft_preprocessing(cfg);

%   If markers are present:
if ~isempty(NameVal.events)
%   Check if beginning and end markers are correct. Some files only mark end of recording. 
    timeUntilEnd = (size(data_raw.trial{1},2) ./ data_raw.fsample) % Estimated length of recording
    
    %   If recording is under the expected 5 minutes:
    if  timeUntilEnd < 300
        fullRec = timeUntilEnd;% Timestamp of end to warn user later.
        cfg.trl(2) = cfg.trl(1); %  Assume marker is for end of 5 min. rest.
        cfg.trl(1) = cfg.trl(1)-(305*data_raw.fsample); %   Take 305 seconds before end marker.
        data_raw = ft_preprocessing(cfg);
    end
end


%%   Downsample only if requested.
if ~isempty(NameVal.sf)
    cfg = [];
    cfg.resamplefs = NameVal.sf;
    cfg.detrend = 'no';
    data_raw = ft_resampledata(cfg,data_raw);
end

%%  Filter
%   High pass
cfg= [];
cfg.hpfilter   = 'yes';
cfg.hpfreq     = NameVal.hpf;
cfg.hpfilttype = 'firws';       %   preserve phase

%   Low pass
cfg.lpfilter   = 'yes';
cfg.lpfreq     = NameVal.lpf;
cfg.lpfilttype = 'firws';       % linear-phase low-pass

%   define window (e.g., Hamming)
cfg.firws.window = 'hamming';

%   Filter.
data_filt = ft_preprocessing(cfg, data_raw);

%%  Channel/Epoch rejection
%   Cut signal into 5-second non-overlapping windows.
cfg = [];
cfg.length = 5;
cfg.overlap = 0;
data_epoch = ft_redefinetrial(cfg,data_filt);

%   Warn user that full recording is displayed
if exist('fullRec','var')
    msgbox(["Only end marker detected; Showing 305s before End marker."]);
end

%   Setup rejection interface
cfg = [];
cfg.method = 'summary';
data_rej = ft_rejectvisual(cfg,data_epoch); %   Save rejected channels and epochs.

%%  ICA
cfg = [];
cfg.method = 'runica';
cfg.channel = {'all','-ExG1','-ExG2','-ACCx','-ACCy','-ACCz','-Ne','-Ma','-RESP','-GSR','-HR'}; %   Ignore non-scalp signals.
comp = ft_componentanalysis(cfg,data_rej); 

%% Inspect and reject noise components.
%   Visualize components with topography and timeseries
cfg = [];
cfg.layout = 'EEG1010.lay';
cfg.continuous = 'yes';
cfg.viewmode  = 'component';
cfg.blocksize = 10; %   show 10 seconds of data.
ft_databrowser(cfg, comp);

%   User input GUI for listing bad components.
opts.WindowStyle = 'normal'; %  Allow interaction with other windows.
answer = inputdlg({'Components to reject'},'Components',[1 100],{''},opts)

%  Reject components
cfg = [];
cfg.component = str2num(answer{1}); % Components to reject in numeric format.
data_postICA = ft_rejectcomponent(cfg, comp, data_rej); %   Reconstruct signal with noise components removed.

%%   Repair missing channels
%   Reconstructs channels rejected previously to have full-channel dataset.
load('elec1020_neighb.mat'); %load fieldtrip's neighbor template.
cfg = [];
cfg.neighbours = neighbours;
cfg.method = 'spline'; %   Interpolate from nearest neighbours.
cfg.layout = 'EEG1010.lay';
elec = ft_read_sens('standard_1020.elc');
cfg.senstype = 'eeg';
cfg.elec = elec;
cfg.missingchannel = data_postICA.cfg.previous{2}.badchannel; % Channels rejected from manual artifact rejection.
data_repaired = ft_channelrepair(cfg,data_postICA); %   Repair channels.

%%  Rereference
cfg = [];
cfg.reref = 'yes';
cfg.refchannel = 'all'; % Or specific refs
cfg.refmethod = 'avg'; %    reference mean of neighboring channels.
data_reref = ft_preprocessing(cfg, data_repaired);

%%  Save Output
%   Saves to current directory.
saveName = [NameVal.subID,'_processed.mat'];
save(saveName,'data_reref')
return