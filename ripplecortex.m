%% EEG_RIPPLE_ANALYSIS.M  -  One-click EEG figure generator (34 figures): generic EEG + epilepsy HFO / N3 + filtering, group topomaps, ripple-locked ERP, DIPFIT, biomarkers + EEGLAB STUDY (Focal vs Generalized) (MATLAB + EEGLAB)
% =========================================================================
clear; clc; close all;
tAll = tic;

%% 1. PARAMETERS  (edit this section only) --------------------------------------------------
% ---- paths ----
cfg.eeglabPath    = '';          % e.g. 'C:\toolboxes\eeglab2024.0'  ('' = EEGLAB already on the path)
cfg.dataPath      = 'ds003555';      % ONE file, or a FOLDER (every file with the first matching extension = one subject)
cfg.fileExts      = {'.set', '.edf', '.bdf', '.mat', '.csv'};   % extensions searched in a folder, in priority order
cfg.outDir        = 'graphs';    % figures are saved here
% ---- data details (only needed for .csv / .mat without a sampling rate) ----
cfg.rawFs         = 250;         % sampling rate in Hz for .csv/.mat files that do not store it
cfg.chanlocsFile  = '';          % optional electrode file (.ced/.locs/.elp/.sfp); '' = standard 10-20/10-5 lookup by name
cfg.removeChannels = {'A1','A2','T1','T2','ECG','EKG','EOG','HEOG','VEOG','Status','Trigger','STI 014','EDF Annotations','Event','Marker'};
cfg.keepChannels  = {};          % {} = keep all remaining channels; or e.g. {'Fz','Cz','Pz','Oz'}
% ---- optional grouping of files (e.g. eyes open vs closed stored as separate files) ----
cfg.groupPatterns = {'focal', 'generalized'};   % a file belongs to the group whose pattern is in its file name (then the participants table, then the folder name)
cfg.groupNames    = {'Focal epilepsy', 'Generalized epilepsy'};   % display names ({} = use the patterns)
cfg.generalizedIds = [2 4 8 13 14 16 17 21 30];   % ds003555: patients with generalized epilepsy (Table 1, Cserpan 2021); all other patients are focal. [] = use names/table instead
cfg.groupFile     = fullfile('ds003555','participants.tsv');          % optional participants table (.tsv/.csv): first column = participant id found in the file name
cfg.groupColumn   = '';          % ... and the name of the column holding the diagnosis text, e.g. 'diagnosis'
cfg.autoDownload  = true;        % true = fetch the ds003555 subset automatically when fewer than 8 recordings are found
cfg.download.nPerGroup = 21;     % patients per group to download: 21 focal + 9 generalized = ALL 30 patients (first run takes hours; later runs skip finished files)
cfg.download.maxMB     = 2500;   % a patient is skipped if the part of its EDF that is needed is larger than this (MB)
cfg.runGeneric    = true;        % false = skip the generic figures 1-15 (ERP, ICA ...) and make only the epilepsy/HFO figures
cfg.genericMaxMin = 10;          % generic figures use only the first N minutes of each recording (0 = whole recording; ICA on a whole night is very slow)
% ---- preprocessing ----
cfg.resampleTo    = 250;         % Hz; 0 = keep original rate
cfg.bandpass      = [0.5 40];    % [high-pass low-pass] in Hz; use [] for the low-pass to disable it
cfg.notchHz       = 50;          % mains frequency (50 or 60 Hz); 0 = off (ignored if low-pass is far below it)
cfg.reref         = 'average';   % 'average' | 'none' | {'M1','M2'} (linked mastoids)
cfg.cleanrawdata.enable      = true;    % remove flat/noisy channels with clean_rawdata (if plugin installed)
cfg.cleanrawdata.channelCrit = 0.8;     % min correlation with neighbours (lower = removes fewer channels)
cfg.cleanrawdata.burst       = 'off';   % ASR burst criterion, e.g. 20 (changes the data!) or 'off' (recommended for HFO/spectral work)
cfg.ica.enable    = true;        % run ICA on a 1 Hz high-passed copy and apply weights to the data
cfg.ica.method    = 'runica';    % 'runica' (infomax) | 'picard' (if plugin installed)
cfg.ica.minChannels = 8;         % ICA is skipped for fewer channels
cfg.ica.muscleThr = 0.8;         % ICLabel probability above which a component is removed as Muscle
cfg.ica.eyeThr    = 0.8;         % ... as Eye (blinks/saccades)
cfg.ica.nShow     = 20;          % number of components drawn in the ICA figures
% ---- epoching / conditions ----
% Define conditions as event-type lists. Leave EMPTY to auto-pick the two most frequent event types.
% Example:  cfg.conditions(1).name = 'Target';     cfg.conditions(1).events = {'S  1','S  2'};
%           cfg.conditions(2).name = 'Non-target'; cfg.conditions(2).events = {'S  3'};
cfg.conditions    = struct('name', {'N3 sleep','N2 sleep'}, 'events', {{'N3'},{'N2'}});   % ds003555 has no stimuli: sleep-stage epochs (see cfg.stageEpochs)
cfg.stageEpochs   = true;        % no events in the file: cut 2-s epochs from the expert-scored N2 / N3 / REM intervals (derivatives/DataIntervals.tsv)
cfg.stageIntervals = 1;          % how many 5-min intervals per sleep stage
cfg.epochSec      = [-0.2 0.8];  % epoch window in seconds relative to the event
cfg.baselineMs    = [-200 0];    % baseline in ms (clamped to the epoch window)
cfg.epochRejectUV = 400;         % reject epochs with |amplitude| above this (microvolts)
cfg.minTrials     = 10;          % minimum trials per condition
cfg.erpChannels   = {};          % {} = Fz, Cz, Pz if present (else the first 3 channels)
cfg.negativeUp    = false;       % true = plot negative voltage upward (ERP convention in some labs)
cfg.topoTimesMs   = [100 200 300 400];   % time points for scalp maps
cfg.topoWinMs     = 20;          % each map averages this many ms centred on the time point
cfg.compWinMs     = [250 500];   % window for the condition comparison (mean amplitude)
% ---- time-frequency ----
cfg.tf.freqs      = [3 40];      % Hz range for ERSP/ITC
cfg.tf.nfreqs     = 30;          % number of frequencies
cfg.tf.cycles     = [3 0.5];     % wavelet cycles [min  factor]: [3 0.5] = 3 cycles at lowest, growing slowly
cfg.tf.timesOut   = 200;         % time points in output
cfg.tf.channel    = '';          % channel label for ERSP/ITC ('' = first ERP channel)
cfg.specWindowSec = 2;           % spectrogram window length (s)
cfg.specMaxSec    = 120;         % spectrogram of the first N seconds of the recording
% ---- spectra / bands ----
cfg.psdWinSec     = 2;           % Welch window (s): frequency resolution = 1/window
cfg.psdMaxHz      = 45;          % upper limit of PSD plots
cfg.psdChannels   = {};          % channels for the per-channel PSD figure ({} = first 12)
cfg.bandNames     = {'Delta','Theta','Alpha','Beta','Gamma'};
cfg.bandEdges     = [1 4; 4 8; 8 13; 13 30; 30 45];    % Hz, one row per band
% ---- raw signal view ----
cfg.rawChannels   = {};          % {} = first 'maxRawChannels' channels
cfg.maxRawChannels = 8;
cfg.rawWindowSec  = [0 10];      % time window to display (seconds)
% ---- connectivity ----
cfg.conn.method   = 'corr';      % 'corr' (Pearson correlation) | 'coh' (magnitude-squared coherence in cfg.conn.band)
cfg.conn.band     = [8 13];      % Hz, used by 'coh'
cfg.conn.maxSec   = 120;         % use at most this many seconds of data
% ---- classification (built-in regularised linear discriminant, no toolbox needed) ----
cfg.clf.cond      = [1 2];       % which two conditions to classify
cfg.clf.kfold     = 5;           % cross-validation folds
cfg.clf.binMs     = 100;         % features = mean amplitude per channel per time bin of this width (from 0 ms)
% ---- epilepsy: N3 sleep and high-frequency oscillations (figures 16-28) ----
cfg.hfo.enable      = true;          % false = skip the whole HFO/N3 module
cfg.hfo.band        = [80 250];      % ripple band (Hz)
cfg.hfo.minFs       = 600;           % files sampled more slowly than this cannot show ripples and are skipped
cfg.hfo.maxFs       = 1000;          % faster files are resampled to this rate (memory/time)
cfg.hfo.reref       = 'average';     % 'average' | 'none' for the HFO analysis
cfg.hfo.thrSD       = 3;             % detection threshold = mean + thrSD x SD of the ripple-band envelope (per channel and N3 block)
cfg.hfo.minDurMs    = 10;            % shortest accepted event (ms)
cfg.hfo.maxDurMs    = 200;           % longest accepted event (ms)
cfg.hfo.mergeMs     = 10;            % detections closer than this are merged
cfg.hfo.minPeaks    = 4;             % at least this many oscillation peaks inside the event
cfg.hfo.maxChanFrac = 0.8;           % an event seen on >= this fraction of channels at once is treated as an artefact (needs >= 5 channels)
cfg.hfo.minSegSec   = 20;            % N3 blocks shorter than this are ignored
cfg.hfo.snipHalfSec = 0.2;           % half-width (s) of the stored event windows
cfg.hfo.maxSnip     = 150;           % stored event windows per file (waveforms and spectrograms)
cfg.hfo.psdWinSec   = 2;             % Welch / coherence window (s)
cfg.hfo.maxWin      = 600;           % use at most this many windows per file for spectra and coherence
cfg.hfo.bands       = struct('name', {'Delta', 'Theta', 'Alpha', 'Sigma', 'Beta', 'Gamma', 'Ripple'}, ...
                             'edges', {[0.5 4], [4 8], [8 12], [12 16], [16 30], [30 45], [80 250]});
cfg.hfo.connBands   = {[0.5 4], [12 16]};   % coherence bands (Hz): slow waves and sleep spindles
cfg.hfo.kfold       = 5;             % cross-validation folds (reduced automatically for small groups)
cfg.hfo.nRepeat     = 10;            % repeated random fold splits
cfg.hfo.nPerm       = 500;           % permutations for p-values
cfg.n3.patterns     = {'N3', 'stage 3', 'stage3', 'S3', 'SWS', 'NREM3', 'NREM 3', 'N 3', 'slow wave'};   % event names that mean N3 (case-insensitive)
cfg.n3.epochSec     = 30;            % epoch length used if an annotation has no duration
cfg.n3.swAmpUV      = 75;            % AASM slow wave: peak-to-peak > 75 uV in 0.5-2 Hz
cfg.n3.swFraction   = 0.20;          % N3 if >= 20% of the epoch is slow-wave activity (used only when the file has no stage annotations)
cfg.n3.fallbackAll  = true;          % no N3 found at all: analyse the whole recording (a warning is printed)
% ---- ripple-locked ERP (event-related average of the 1-30 Hz EEG around each detected ripple; Figure 31) ----
cfg.lock.enable    = true;
cfg.lock.preSec    = 0.5;            % window before the ripple peak (s); the first 0.2 s are the baseline
cfg.lock.postSec   = 0.5;            % window after the ripple peak (s)
cfg.lock.bandpass  = [1 30];         % Hz
cfg.lock.maxEvents = 1500;           % at most this many events per file enter the average
cfg.lock.winsMs    = [250 350; 0 100];   % scalp-map windows (ms from the ripple peak): a late 250-350 ms window and 0-100 ms
% ---- DIPFIT source localisation (Figure 32) ----
cfg.dipfit.enable    = true;
cfg.dipfit.bandpass  = [1 40];       % Hz
cfg.dipfit.fs        = 250;          % Hz
cfg.dipfit.brainProb = 0.5;          % ICLabel 'Brain' probability needed to fit a component (at least 3 components are always fitted)
cfg.dipfit.maxComps  = 12;           % at most this many components per file
cfg.dipfit.maxRV     = 0.30;         % keep dipoles with residual variance below this fraction
% ---- output ----
cfg.exampleSubject = 6;          % file number used for single-subject figures
cfg.showFigures   = false;       % true = every figure stays open while running (can freeze MATLAB on long runs); they are always saved
cfg.showAtEnd     = false;        % true = open all saved figures on screen after everything is finished
cfg.useCheckpoint = false;        % true = reuse graphs/checkpoint_S.mat (results of the long analysis) if it exists; delete it to recompute
cfg.study.enable  = true;         % true = build the EEGLAB STUDY (Focal vs Generalized, N3 epochs), precompute channel measures, save graphs/study/FocalVsGeneralized.study
cfg.dpi           = 300;
cfg.fontSize      = 12;
cfg.figSize       = [1100 650];  % pixels
% ---- which figures, in which order (delete keys you do not need) ----
cfg.figureOrder = {'raw','filtered','psd_all','psd_channels','bandpower','ica_topo','ica_act', ...
                   'erp','diffwave','topomaps','tf','spectrogram','connectivity','conditions','classification', ...
                   'electrodes','n3','hfo_wave','hfo_tf','hfo_rate','hfo_dist','hfo_topo','hfo_diff','hfo_region','hfo_psd','hfo_conn','hfo_stats','hfo_class', ...
                   'filtering','topo_bands','erp_group','dipfit','biomarkers','pipeline'};

%% 2. SET-UP: folders, log file, graphics defaults, EEGLAB, dependency check ---------------
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
diary off;
logFile = fullfile(cfg.outDir, 'run_log.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);                                     % everything printed below is also saved to run_log.txt
say('=== EEG figure generator started ===');

% Default look of all figures: readable fonts, white background, clean lines
set(groot, 'DefaultAxesFontSize', cfg.fontSize, 'DefaultTextFontSize', cfg.fontSize, ...
    'DefaultLineLineWidth', 1.3, 'DefaultAxesBox', 'on', 'DefaultAxesLayer', 'top');

% EEGLAB: the script looks for eeglab.m by itself (your cfg.eeglabPath first, then the usual places such as
% Downloads, Documents, Desktop, C:\toolboxes). If it still cannot find it, it asks you once to pick the folder.
eeglabRoot = locate_eeglab(cfg);
if isempty(eeglabRoot) && usejava('desktop')
    say('EEGLAB not found automatically. A window will ask you to select the folder that contains eeglab.m ...');
    pick = uigetdir(pwd, 'Select the EEGLAB folder (the one that contains eeglab.m)');
    if ischar(pick) && isfile(fullfile(pick, 'eeglab.m')), eeglabRoot = pick; end
end
if isempty(eeglabRoot)
    error('main:eeglab', ['EEGLAB was not found on this computer.\n' ...
        '  1) Download it from https://sccn.ucsd.edu/eeglab/download.php and unzip it (for example to C:\\toolboxes).\n' ...
        '  2) Open the unzipped folder and check that eeglab.m is directly inside it.\n' ...
        '  3) Put that folder in cfg.eeglabPath at the top of main.m and run again.']);
end
say('Using EEGLAB at: %s', eeglabRoot);
say('(to skip the search next time, set cfg.eeglabPath = ''%s'';)', eeglabRoot);
if exist('eeglab', 'file') ~= 2, addpath(eeglabRoot); end   % add ONLY the main EEGLAB folder (not with subfolders)
eeglab nogui;                                        % start EEGLAB without its window (adds all functions/plugins to the path)
close all force;

dep = check_dependencies();                          % tells you what is installed and what will be skipped
if ~dep.pwelch
    error('main:deps', 'pwelch not found: install the Signal Processing Toolbox (Home > Add-Ons).');
end

%% 3. FIND FILES AND PROCESS EVERY SUBJECT ---------------------------------------------------
files = find_files(cfg);
if cfg.autoDownload && strcmp(cfg.dataPath, 'ds003555') && exist('download_ds003555', 'file') == 2
    say('Checking / downloading the ds003555 subset (needs internet on the first run; finished files are skipped) ...');
    [stNet, ~] = system('curl.exe -s -I -m 10 -o NUL https://s3.amazonaws.com/openneuro.org/ds003555/dataset_description.json');   % quick internet test (10 s)
    try
        if stNet ~= 0
            error('no internet connection (s3.amazonaws.com cannot be reached), the download is skipped');
        end
        download_ds003555('ds003555', cfg.download.nPerGroup, cfg.download.maxMB);           % real focal vs generalized pediatric scalp EEG
    catch ME
        say('!! The download did not finish (%s). Continuing with the recordings that are complete; run again later to add the rest.', ME.message);
    end
    files = find_files(cfg);
end
nFiles = numel(files);
say('Found %d file(s) to process.', nFiles);
if nFiles == 0
    error('main:nofiles', 'No data files found in "%s" with extensions %s.', cfg.dataPath, strjoin(cfg.fileExts, ', '));
end
cfg.exampleSubject = min(max(1, cfg.exampleSubject), nFiles);

ckpt = fullfile(cfg.outDir, 'checkpoint_S.mat');
useCk = cfg.useCheckpoint && isfile(ckpt);
if useCk                                         % a checkpoint from a run with a different number of recordings is ignored
    try, Lc = load(ckpt, 'S'); useCk = isfield(Lc.S, 'subj') && numel(Lc.S.subj) == nFiles; catch, useCk = false; end
    clear Lc
end
if useCk
    say('Loading the saved analysis results from %s (delete this file to recompute everything) ...', ckpt);
    L = load(ckpt, 'S'); S = L.S; clear L
else
genericKeys = {'raw','filtered','psd_all','psd_channels','bandpower','ica_topo','ica_act','erp','diffwave','topomaps','tf','spectrogram','connectivity','conditions','classification'};
S = struct('subj', [], 'ex', [], 'groupNames', {{}}, 'H', [], 'D', []);
if ~isempty(cfg.groupNames)
    S.groupNames = cfg.groupNames;
else
    S.groupNames = cfg.groupPatterns;
end
if cfg.runGeneric
    subj = repmat(new_result(), 0, 1);
    for s = 1:nFiles
        try
            R = process_subject(files{s}, cfg, dep, s == cfg.exampleSubject, s);
            if isempty(cfg.erpChannels) && ~isempty(R.erpLabels)
                cfg.erpChannels = R.erpLabels;           % keep the SAME ERP channels for all later subjects
            end
            R.group = assign_group(files{s}, cfg);       % group number from the file name (0 = no match)
            subj(end+1, 1) = R; %#ok<SAGROW>
        catch ME
            say('!! Subject %d (%s) FAILED and is skipped: %s', s, files{s}, ME.message);
        end
    end
    if isempty(subj)
        error('main:nosubj', 'No subject could be processed. See the messages above.');
    end
    if isempty(cfg.groupPatterns) || ~any([subj.group] > 0)
        if ~isempty(cfg.groupPatterns)
            say('No file name matched cfg.groupPatterns (%s): the generic figures treat all files as one group.', strjoin(cfg.groupPatterns, ', '));
        end
        for i = 1:numel(subj), subj(i).group = 1; end
        S.groupNames = {'All files'};
    end
    S.subj = subj;
    S.ex   = subj(find(arrayfun(@(r) ~isempty(r.clean), subj), 1));   % example subject (has full signals)
    if isempty(S.ex)
        error('main:noex', 'The example subject failed; set cfg.exampleSubject to another file.');
    end
else
    cfg.figureOrder = cfg.figureOrder(~ismember(cfg.figureOrder, genericKeys));
    say('cfg.runGeneric = false: figures 1-15 skipped.');
end

if ~isempty(S.H) || ~isempty(S.subj), save(ckpt, 'S', '-v7.3'); end    % checkpoint 1
%% 3b. EPILEPSY MODULE: N3 sleep, ripple (80-250 Hz) detection, spectra and connectivity for every file ----------
if cfg.hfo.enable && any(ismember(cfg.figureOrder, hfo_keys()))
    say('--- N3 / HFO analysis of %d file(s) ---', nFiles);
    Hc = cell(nFiles, 1);
    for s = 1:nFiles
        try
            Hc{s} = hfo_subject(files{s}, cfg, dep, s);
        catch ME
            say('!! HFO analysis of file %d (%s) FAILED and is skipped: %s', s, files{s}, ME.message);
        end
    end
    Hc = Hc(~cellfun(@isempty, Hc));
    if ~isempty(Hc), S.H = [Hc{:}]; end
    if ~isempty(S.H)
        say('HFO analysis finished: %d file(s) usable (%d in group 1, %d in group 2).', numel(Hc), nnz([S.H.group] == 1), nnz([S.H.group] == 2));
    else
        say('HFO analysis finished: no file was usable (needs >= %g Hz sampling and an N3 block).', cfg.hfo.minFs);
    end
end

if ~isempty(S.H), save(ckpt, 'S', '-v7.3'); end    % checkpoint 2 (after the ripple analysis)
end   % if ~useCk
if isempty(S.D)   % DIPFIT is (re)computed whenever no dipoles are stored, also after loading a checkpoint
%% 3c. DIPFIT: ICA + equivalent current dipoles of the brain components of every file ----------
if cfg.dipfit.enable && any(strcmp(cfg.figureOrder, 'dipfit'))
    if exist('pop_dipfit_settings', 'file') ~= 2
        say('DIPFIT plugin not installed: Figure 32 will be skipped.');
    else
        if exist('ft_defaults', 'file') ~= 2 && exist('plugin_askinstall', 'file') == 2     % DIPFIT needs the Fieldtrip-lite plugin
            say('Installing the EEGLAB plugin Fieldtrip-lite (needed by DIPFIT; internet required, one time) ...');
            try
                plugin_askinstall('Fieldtrip-lite', 'ft_defaults', true);
                eeglab nogui; close all force;
            catch ME
                say('   Fieldtrip-lite installation failed: %s', ME.message);
            end
            if exist('ft_defaults', 'file') ~= 2                       % fallback: download the zip with curl.exe (MATLAB itself cannot reach the plugin server)
                try
                    plugDir = fullfile(fileparts(which('eeglab')), 'plugins');
                    zipF = fullfile(tempdir, 'fieldtrip-lite.zip');
                    say('Fallback: downloading Fieldtrip-lite with curl.exe (about 100 MB) ...');
                    [stC, outC] = system(['curl.exe -L --retry 5 -o "' zipF '" "https://sccn.ucsd.edu/eeglab/plugins/fieldtrip-lite-20250523.zip"']);
                    if stC ~= 0, say('   curl failed: %s', strtrim(outC)); end
                    say('Unzipping Fieldtrip-lite into %s ...', plugDir);
                    unzip(zipF, plugDir);
                    ff = dir(fullfile(plugDir, '**', 'ft_defaults.m'));
                    if ~isempty(ff)
                        addpath(ff(1).folder); ft_defaults;
                        say('   Fieldtrip-lite ready: %s', ff(1).folder);
                    end
                catch ME2
                    say('   Fallback installation failed: %s', ME2.message);
                end
            end
        end
        if exist('ft_defaults', 'file') ~= 2
            say('Fieldtrip-lite is not available: DIPFIT (Figure 32) is skipped. Install it by hand: EEGLAB > File > Manage EEGLAB extensions > Fieldtrip-lite.');
            cfg.dipfit.enable = false;
        end
    end
end
if cfg.dipfit.enable && any(strcmp(cfg.figureOrder, 'dipfit')) && exist('ft_defaults', 'file') == 2
    if true
        say('--- DIPFIT source localisation of %d file(s) ---', nFiles);
        Dc = cell(nFiles, 1);
        for s = 1:nFiles
            try
                Dc{s} = dipfit_subject(files{s}, cfg, dep, s);
            catch ME
                say('!! DIPFIT of file %d (%s) FAILED and is skipped: %s', s, files{s}, ME.message);
            end
        end
        Dc = Dc(~cellfun(@isempty, Dc));
        if ~isempty(Dc), S.D = [Dc{:}]; end
        say('DIPFIT finished: %d file(s), %d dipole(s) kept in total.', numel(Dc), sum(arrayfun(@(d) size(d.pos, 1), S.D)));
    end
end

save(ckpt, 'S', '-v7.3');    % checkpoint 3 (everything computed)
end

%% 3d. EEGLAB STUDY: Focal vs Generalized epilepsy (N3 epochs) - build, precompute channel measures, save ----------
if cfg.study.enable, run_study(files, cfg, dep); end

%% 4. CREATE, NUMBER AND SAVE THE FIGURES ----------------------------------------------------
reg = figure_registry();
status = cell(numel(cfg.figureOrder), 3);
say('--- Generating %d figure(s) ---', numel(cfg.figureOrder));
for k = 1:numel(cfg.figureOrder)
    key = cfg.figureOrder{k};
    j = find(strcmp({reg.key}, key), 1);
    if isempty(j)
        say('Figure %02d: unknown key "%s" (valid keys: %s)', k, key, strjoin({reg.key}, ', '));
        status(k, :) = {k, key, 'UNKNOWN KEY'};
        continue
    end
    fname = sprintf('Figure_%02d_%s', k, reg(j).name);
    try
        fig = reg(j).fcn(S, cfg, dep);               % each figure function returns a figure handle (or [] = cannot be made)
        if isempty(fig)
            status(k, :) = {k, fname, 'SKIPPED (see message above)'};
        else
            save_figure(fig, cfg, fname);
            status(k, :) = {k, fname, 'saved'};
            say('Figure %02d saved: %s', k, fname);
        end
    catch ME
        if ~cfg.showFigures, close all force; end
        status(k, :) = {k, fname, ['FAILED: ' ME.message]};
        say('!! Figure %02d (%s) FAILED: %s', k, key, ME.message);
    end
end

%% 5. SUMMARY -------------------------------------------------------------------------------------------
say('=== SUMMARY (%.1f min) ===', toc(tAll) / 60);
for k = 1:size(status, 1)
    say('  %02d  %-40s %s', status{k, 1}, status{k, 2}, status{k, 3});
end
say('Figures are in: %s', fullfile(pwd, cfg.outDir));
if cfg.showAtEnd
    ff = dir(fullfile(cfg.outDir, 'Figure_*.fig'));
    for q = 1:numel(ff)
        try, openfig(fullfile(ff(q).folder, ff(q).name), 'new', 'visible'); drawnow; catch, end
    end
end
diary off;

%% =============================== LOCAL FUNCTIONS ==============================================
function say(fmt, varargin)
% Print a time-stamped progress message in the Command Window (and in run_log.txt).
fprintf('[%s] %s\n', char(datetime('now', 'Format', 'HH:mm:ss')), sprintf(fmt, varargin{:}));
end

function run_study(files, cfg, dep)
% Build, precompute, test and save an EEGLAB STUDY: Focal vs Generalized epilepsy (N3 sleep).
sd = fullfile(cfg.outDir, 'study'); if ~exist(sd, 'dir'), mkdir(sd); end
gname = {'Focal', 'Generalized'};
cmds = {}; n = 0;
for s = 1:numel(files)
    try
        g = assign_group(files{s}, cfg);
        if g == 0, continue; end
        sub = regexp(files{s}, 'sub-\d+', 'match', 'once');
        EEG = load_dataset(files{s}, cfg, dep);
        [EEG, ok] = stage_segments(EEG, files{s}, cfg);
        if ~ok, error('no scored sleep intervals'); end
        EEG = select_channels(EEG, cfg);
        EEG = attach_locations(EEG, cfg);
        EEG = pop_resample(EEG, 250);
        EEG = pop_eegfiltnew(EEG, 1, 40);
        EEG = pop_reref(EEG, []);
        EEG = pop_epoch(EEG, {'N3'}, [0 2]);          % 2-s N3 epochs
        bad = squeeze(max(max(abs(EEG.data), [], 2), [], 1)) > cfg.epochRejectUV;
        if any(bad), EEG = pop_select(EEG, 'notrial', find(bad)); end
        EEG.setname = sub; EEG.subject = sub; EEG.group = gname{g}; EEG.condition = 'N3';
        EEG = pop_saveset(EEG, 'filename', [sub '.set'], 'filepath', sd);
        n = n + 1;
        cmds{end+1} = {'index', n, 'load', fullfile(sd, [sub '.set']), 'subject', sub, 'condition', 'N3', 'group', gname{g}}; %#ok<AGROW>
        say('STUDY: %s -> %s (%d epochs)', sub, gname{g}, EEG.trials);
    catch ME
        say('!! STUDY: file %d skipped: %s', s, ME.message);
    end
end
if n < 4, say('STUDY: too few datasets, not created.'); return; end
STUDY = []; ALLEEG = [];
[STUDY, ALLEEG] = std_editset(STUDY, ALLEEG, 'name', 'Focal vs Generalized epilepsy', 'task', 'N3 sleep', ...
    'commands', cmds, 'updatedat', 'on', 'savedat', 'off', 'rmclust', 'on');
[STUDY, ALLEEG] = std_checkset(STUDY, ALLEEG);
% precompute channel measures (same as Study > Precompute channel measures)
[STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {}, 'interp', 'on', 'recompute', 'on', ...
    'erp', 'on', 'spec', 'on', 'specparams', {'specmode', 'fft', 'logtrials', 'off'}, ...
    'ersp', 'on', 'itc', 'on', 'erspparams', {'cycles', [3 0.8], 'nfreqs', 50, 'ntimesout', 100, 'baseline', NaN});
% group statistics: permutation + FDR
STUDY = pop_statparams(STUDY, 'groupstats', 'on', 'condstats', 'off', 'method', 'perm', 'naccu', 500, 'mcorrect', 'fdr', 'alpha', 0.05);
STUDY = pop_specparams(STUDY, 'plotgroups', 'apart', 'freqrange', [1 40]);
labs = {ALLEEG(1).chanlocs.labels};
chans = labs(ismember(lower(labs), {'fz', 'cz', 'pz'}));
for c = 1:numel(chans)
    try
        STUDY = std_specplot(STUDY, ALLEEG, 'channels', chans(c), 'design', 1);
        exportgraphics(gcf, fullfile(cfg.outDir, sprintf('STUDY_Spectrum_%s.png', chans{c})), 'Resolution', cfg.dpi); close(gcf);
        STUDY = std_erspplot(STUDY, ALLEEG, 'channels', chans(c), 'design', 1);
        exportgraphics(gcf, fullfile(cfg.outDir, sprintf('STUDY_ERSP_%s.png', chans{c})), 'Resolution', cfg.dpi); close(gcf);
    catch ME
        say('   STUDY plot %s failed: %s', chans{c}, ME.message);
    end
end
[STUDY, ALLEEG] = pop_savestudy(STUDY, ALLEEG, 'filename', 'FocalVsGeneralized.study', 'filepath', sd); %#ok<ASGLU>
say('STUDY saved: %s', fullfile(sd, 'FocalVsGeneralized.study'));
end

function dep = check_dependencies()
% Report which functions/plugins are available; later steps adapt automatically.
chk = @(n) exist(n, 'file') > 0 || exist(n, 'builtin') > 0;
dep.pwelch    = chk('pwelch');
dep.iclabel   = chk('pop_iclabel');
dep.clean     = chk('pop_clean_rawdata');
dep.biosig    = chk('pop_biosig');
dep.newtimef  = chk('newtimef');
dep.topoplot  = chk('topoplot');
dep.stats     = true;    % t-tests / confidence intervals are implemented inside this script (no toolbox needed)
dep.classify  = true;    % linear discriminant, confusion matrix and ROC are implemented inside this script
items = {'pwelch (Signal Processing Toolbox)', dep.pwelch, 'REQUIRED'; ...
         'topoplot / newtimef (EEGLAB)', dep.topoplot && dep.newtimef, 'REQUIRED for maps and ERSP'; ...
         'ICLabel plugin', dep.iclabel, 'automatic artefact-component labelling'; ...
         'clean_rawdata plugin', dep.clean, 'bad-channel removal'; ...
         'Biosig plugin (pop_biosig)', dep.biosig, 'needed for .edf/.bdf files'; ...
         'Statistics / classification tools', true, 'built into this script (Statistics Toolbox not needed)'};
say('Dependency check:');
for i = 1:size(items, 1)
    if items{i, 2}, st = 'found  '; else, st = 'MISSING'; end
    say('   %s  %-40s (%s)', st, items{i, 1}, items{i, 3});
end
end

function files = find_files(cfg)
% A single file, or all files with the first extension (in cfg.fileExts) that exists in the folder.
p = cfg.dataPath;
if isfile(p)
    files = {p};
    return
end
files = {};
if ~isfolder(p), return; end
for e = 1:numel(cfg.fileExts)
    d = dir(fullfile(p, '**', ['*' cfg.fileExts{e}]));
    d = d(~[d.isdir]);
    d = d(~contains({d.folder}, 'derivatives'));          % BIDS derivatives hold processed copies, not raw recordings
    if any(isfile(fullfile({d.folder}, strcat({d.name}, '.ok'))))   % shortened downloads (download_ds003555) are marked with .ok: use only those
        d = d(isfile(fullfile({d.folder}, strcat({d.name}, '.ok'))));
    end
    if ~isempty(d)
        files = sort(fullfile({d.folder}, {d.name}));
        return
    end
end
end

function R = new_result()
% Template so that all subjects share identical fields (needed to build a struct array).
R = struct('file', '', 'name', '', 'group', 1, 'labels', {{}}, 'chanlocs', [], 'srate', 0, ...
    'f', [], 'psd', [], 'psdMean', [], 'bandAbs', [], 'bandRel', [], ...
    'times', [], 'erpLabels', {{}}, 'cond', struct('name', {}, 'nTrials', {}, 'erpAll', {}, 'erpSel', {}, 'feat', {}), ...
    'raw', [], 'filt', [], 'clean', [], 'ica', [], 'ep', {{}});
end

function [EEG, ok] = stage_segments(EEG, file, cfg)
% Build a short recording made of the first expert-scored N2, N3 and REM intervals and mark an event every 2 s inside each
% (event type = sleep stage), so that ERP-style, time-frequency and classification figures can be made without stimuli.
ok = false;
try
    ik = strfind(file, 'sub-'); sub = regexp(file(ik(end):end), '^sub-\d+', 'match', 'once');
    dfile = fullfile(file(1:ik(1) - 1), 'derivatives', sub, 'ses-01', 'eeg', 'DataIntervals.tsv');
    if ~isfile(dfile), return; end
    T = readtable(dfile, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
    seg = zeros(0, 2); lab = {};
    for st = {'N2', 'N3', 'REM'}
        r = find(strcmpi(strtrim(T.SleepStage), st{1}), cfg.stageIntervals);
        for q = r(:)'
            a = T.StartInd(q) + 1; b = min(T.EndInd(q), EEG.pnts);
            if b > a, seg(end+1, :) = [a b]; lab{end+1} = st{1}; end %#ok<AGROW>
        end
    end
    if isempty(seg), return; end
    [~, o] = sort(seg(:, 1)); seg = seg(o, :); lab = lab(o);
    fs = EEG.srate; X = []; ev = struct('type', {}, 'latency', {});
    for i = 1:size(seg, 1)
        off = size(X, 2);
        X = [X, EEG.data(:, seg(i, 1):seg(i, 2))]; %#ok<AGROW>
        for t0 = 2:2:(seg(i, 2) - seg(i, 1)) / fs - 2
            ev(end+1) = struct('type', lab{i}, 'latency', off + round(t0 * fs) + 1); %#ok<AGROW>
        end
    end
    EEG.data = X; EEG.pnts = size(X, 2); EEG.xmax = (EEG.pnts - 1) / fs;
    EEG.event = ev; EEG.urevent = []; EEG.epoch = []; EEG.icaact = [];
    EEG = eeg_checkset(EEG, 'eventconsistency');
    say('Generic figures use the expert-scored sleep intervals (%s): %d epochs marked.', strjoin(unique(lab), ', '), numel(ev));
    ok = true;
catch ME
    say('   Could not build sleep-stage epochs (%s): using the first %g min instead.', ME.message, cfg.genericMaxMin);
end
end

function R = process_subject(file, cfg, dep, keepSignals, sIdx)
% Full pipeline for ONE recording. Returns the numbers/signals needed for the figures.
R = new_result();
[~, R.name] = fileparts(file);
R.file = file;
say('--- Subject %d: %s ---', sIdx, R.name);

% (a) load the file (format detected from the extension)
EEG = load_dataset(file, cfg, dep);
say('Loaded: %d channels, %.1f Hz, %.1f s, %d events', EEG.nbchan, EEG.srate, EEG.pnts / EEG.srate, numel(EEG.event));
stageOK = false;
if cfg.stageEpochs && isempty(EEG.event)
    [EEG, stageOK] = stage_segments(EEG, file, cfg);
end
if ~stageOK && cfg.genericMaxMin > 0 && EEG.pnts / EEG.srate > cfg.genericMaxMin * 60
    say('Generic figures: only the first %g min are used (cfg.genericMaxMin).', cfg.genericMaxMin);
    EEG = pop_select(EEG, 'time', [0 cfg.genericMaxMin * 60]);
end

% (b) drop non-EEG channels, attach electrode coordinates (needed for topographies)
EEG = select_channels(EEG, cfg);
EEG = attach_locations(EEG, cfg);

% (c) resample (lower rate = faster ICA/TF; keep >= 2.5x the highest frequency of interest)
if cfg.resampleTo > 0 && abs(EEG.srate - cfg.resampleTo) > 1e-6
    say('Resampling %.1f -> %d Hz', EEG.srate, cfg.resampleTo);
    EEG = pop_resample(EEG, cfg.resampleTo);
end
EEG = eeg_checkset(EEG);
R.raw = []; R.filt = []; R.clean = [];
if keepSignals, R.raw = EEG; end                     % unfiltered copy for the raw-vs-filtered figures

% (d) band-pass (zero-phase FIR) and notch
lo = cfg.bandpass(1);
hi = [];
if numel(cfg.bandpass) > 1, hi = cfg.bandpass(2); end
if isempty(lo) || lo <= 0, lo = []; end
if ~isempty(hi) && (hi <= 0 || hi >= EEG.srate / 2), hi = []; end
say('Filtering: high-pass %s Hz, low-pass %s Hz', num2str(lo), num2str(hi));
EEG = pop_eegfiltnew(EEG, lo, hi);
if cfg.notchHz > 0 && cfg.notchHz < EEG.srate / 2 - 2 && (isempty(hi) || hi > cfg.notchHz - 2)
    say('Notch filter at %g Hz', cfg.notchHz);
    EEG = pop_eegfiltnew(EEG, 'locutoff', cfg.notchHz - 1, 'hicutoff', cfg.notchHz + 1, 'revfilt', 1);
end
if keepSignals, R.filt = EEG; end

% (e) bad-channel removal (clean_rawdata); removed channels are interpolated back afterwards
chanlocsOrig = EEG.chanlocs;
if cfg.cleanrawdata.enable && dep.clean
    try
        EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion', 5, 'ChannelCriterion', cfg.cleanrawdata.channelCrit, ...
            'LineNoiseCriterion', 4, 'Highpass', 'off', 'BurstCriterion', cfg.cleanrawdata.burst, ...
            'WindowCriterion', 'off', 'BurstRejection', 'off', 'Distance', 'Euclidian');
        say('clean_rawdata: removed %d channel(s)', numel(chanlocsOrig) - EEG.nbchan);
    catch ME
        say('clean_rawdata skipped: %s', ME.message);
    end
elseif cfg.cleanrawdata.enable
    say('clean_rawdata plugin not installed: bad-channel removal skipped');
end

% (f) re-reference
if ischar(cfg.reref) && strcmpi(cfg.reref, 'average')
    EEG = pop_reref(EEG, []);
elseif iscell(cfg.reref)
    ridx = find(ismember(lower({EEG.chanlocs.labels}), lower(cfg.reref)));
    if ~isempty(ridx), EEG = pop_reref(EEG, ridx); end
end

% (g) ICA on a 1 Hz high-passed copy (ICA is unstable on slow drifts); weights are then applied to the data
icaInfo = [];
if cfg.ica.enable && EEG.nbchan >= cfg.ica.minChannels
    try
        say('ICA (%s) ...', cfg.ica.method);
        EEGi = pop_eegfiltnew(EEG, 1, []);
        r = rank(double(EEGi.data(:, 1:min(end, round(60 * EEGi.srate)))));   % rank can be < channels (average reference, interpolated channels)
        args = {'icatype', cfg.ica.method};
        if strcmpi(cfg.ica.method, 'runica'), args = [args, {'extended', 1}]; end
        if r < EEGi.nbchan, args = [args, {'pca', r}]; end
        EEGi = pop_runica(EEGi, args{:});
        if dep.iclabel
            try
                EEGi = pop_iclabel(EEGi, 'default');                 % class probabilities per component
                th = nan(7, 2);                                      % rows: Brain, Muscle, Eye, Heart, LineNoise, ChannelNoise, Other
                th(2, :) = [cfg.ica.muscleThr 1];
                th(3, :) = [cfg.ica.eyeThr 1];
                EEGi = pop_icflag(EEGi, th);
            catch ME
                say('ICLabel failed (%s): no component will be removed automatically', ME.message);
            end
        else
            say('ICLabel plugin not installed: no component will be removed automatically');
        end
        EEG.icaweights = EEGi.icaweights; EEG.icasphere = EEGi.icasphere;
        EEG.icawinv = EEGi.icawinv; EEG.icachansind = EEGi.icachansind;
        EEG.etc = EEGi.etc; EEG.reject.gcompreject = EEGi.reject.gcompreject;
        EEG = eeg_checkset(EEG);
        rej = find(EEG.reject.gcompreject);
        if keepSignals
            nIc = min(cfg.ica.nShow, size(EEG.icaweights, 1));
            i1 = max(1, round(cfg.rawWindowSec(1) * EEG.srate) + 1);
            i2 = min(EEG.pnts, round(cfg.rawWindowSec(2) * EEG.srate));
            actAll = (EEG.icaweights(1:nIc, :) * EEG.icasphere) * double(EEG.data(EEG.icachansind, i1:i2));   % activations = unmixing * data
            icaInfo = struct('winv', EEG.icawinv(:, 1:nIc), 'chanlocs', EEG.chanlocs(EEG.icachansind), ...
                'rejected', rej, 'act', actAll, 'times', (i1:i2) / EEG.srate, 'classes', []);
            if isfield(EEG.etc, 'ic_classification')
                icaInfo.classes = EEG.etc.ic_classification.ICLabel.classifications(1:nIc, :);
            end
        end
        say('ICA: %d component(s), %d removed (Muscle/Eye)', size(EEG.icaweights, 1), numel(rej));
        if ~isempty(rej), EEG = pop_subcomp(EEG, rej, 0); end
    catch ME
        say('ICA skipped: %s', ME.message);
    end
end

% (h) interpolate removed channels so that every subject has the same channel set
if EEG.nbchan < numel(chanlocsOrig) && has_locs(chanlocsOrig)
    try
        EEG = pop_interp(EEG, chanlocsOrig, 'spherical');
    catch ME
        say('Interpolation skipped: %s', ME.message);
    end
end
EEG = eeg_checkset(EEG);
if keepSignals, R.clean = EEG; R.ica = icaInfo; end
R.labels = {EEG.chanlocs.labels};
R.chanlocs = EEG.chanlocs;
R.srate = EEG.srate;

% (i) Welch PSD and band power of the cleaned continuous data
[R.psd, R.f] = compute_psd(EEG, cfg);
R.psdMean = mean(R.psd, 2);
[R.bandAbs, R.bandRel] = band_power(R.psd, R.f, cfg);

% (j) epoching per condition (skipped if the file has no usable events)
[ep, names] = epoch_conditions(EEG, cfg);
sel = pick_channels(EEG, cfg.erpChannels, 3);
R.erpLabels = {EEG.chanlocs(sel).labels};
for c = 1:numel(ep)
    R.times = ep{c}.times;
    R.cond(c).name = names{c};
    R.cond(c).nTrials = ep{c}.trials;
    R.cond(c).erpAll = mean(double(ep{c}.data), 3);                   % channels x time (average over trials)
    R.cond(c).erpSel = double(ep{c}.data(sel, :, :));                 % selected channels, all trials
    R.cond(c).feat = extract_features(ep{c}, cfg);
    say('Condition "%s": %d trials kept', names{c}, ep{c}.trials);
end
if keepSignals, R.ep = ep; end
end

function EEG = edf_to_eeg(file)
% Read an EDF with MATLAB's own edfread (no EEGLAB Biosig plugin needed) and build an EEGLAB structure.
try
    info = edfinfo(file);
    tt = edfread(file);
catch ME0
    if ~contains(ME0.message, 'StartTime'), rethrow(ME0); end
    tmpF = fullfile(tempdir, 'edf_fixed_header.edf');           % a few EDFs have a malformed start-time field: copy and repair it
    copyfile(file, tmpF);
    fid = fopen(tmpF, 'r+'); fseek(fid, 168, 'bof'); fwrite(fid, '01.01.0000.00.00', 'char'); fclose(fid);
    info = edfinfo(tmpF);
    tt = edfread(tmpF);
end
names = tt.Properties.VariableNames;
fsAll = double(info.NumSamples(:))' ./ seconds(info.DataRecordDuration);
labsAll = cellstr(info.SignalLabels(:))';
keep = ~contains(lower(labsAll), 'annotation') & fsAll > 0;
fs = mode(fsAll(keep)); keep = keep & abs(fsAll - fs) < 1e-6;      % keep the channels sampled at the main rate
cols = cell(1, nnz(keep)); k = 0;
for i = find(keep)
    v = tt.(names{i});
    if iscell(v), v = vertcat(v{:}); end
    if istimetable(v) || istable(v), v = v{:, 1}; end
    k = k + 1; cols{k} = double(v(:));
end
n = min(cellfun(@numel, cols));
X = zeros(numel(cols), n);
for i = 1:numel(cols), X(i, :) = cols{i}(1:n)'; end
EEG = matrix_to_eeg(X, fs, labsAll(keep));
end

function EEG = load_dataset(file, cfg, dep)
% Read one recording into an EEGLAB EEG structure, whatever the format.
[folder, base, ext] = fileparts(file);
switch lower(ext)
    case '.set'
        EEG = pop_loadset('filename', [base ext], 'filepath', folder);
    case {'.edf', '.bdf'}
        EEG = [];
        if exist('edfread', 'file') ~= 0 && strcmpi(ext, '.edf')
            try
                EEG = edf_to_eeg(file);
            catch ME
                say('   edfread failed (%s): trying the Biosig plugin.', ME.message);
            end
        end
        if isempty(EEG)
            if ~dep.biosig, error('Cannot read %s: MATLAB edfread and the Biosig plugin both failed.', ext); end
            EEG = pop_biosig(file);
        end
    case '.mat'
        M = load(file);
        if isfield(M, 'EEG') && isstruct(M.EEG) && isfield(M.EEG, 'data')
            EEG = M.EEG;                                          % an EEGLAB structure saved in a .mat file
        else
            fn = fieldnames(M);
            best = ''; bestN = 0;
            for i = 1:numel(fn)
                v = M.(fn{i});
                if isnumeric(v) && ismatrix(v) && numel(v) > bestN, best = fn{i}; bestN = numel(v); end
            end
            if isempty(best), error('No numeric matrix found in %s.', file); end
            X = double(M.(best));
            if size(X, 1) > size(X, 2), X = X'; end             % make it channels x samples
            fs = cfg.rawFs;
            for nm = {'fs', 'Fs', 'srate', 'sfreq'}
                if isfield(M, nm{1}), fs = double(M.(nm{1})(1)); break; end
            end
            labels = arrayfun(@(i) sprintf('Ch%d', i), 1:size(X, 1), 'UniformOutput', false);
            EEG = matrix_to_eeg(X, fs, labels);
        end
    case '.csv'
        T = readtable(file);
        isnum = varfun(@isnumeric, T, 'OutputFormat', 'uniform');
        names = T.Properties.VariableNames(isnum);
        drop = ismember(lower(names), {'time', 'timestamp', 'sample', 'index'});
        X = table2array(T(:, isnum));
        X = X(:, ~drop)';
        EEG = matrix_to_eeg(X, cfg.rawFs, names(~drop));
    otherwise
        error('Unsupported file type: %s', ext);
end
% tidy channel names: "EEG Fp1-REF" -> "Fp1"
for i = 1:numel(EEG.chanlocs)
    l = EEG.chanlocs(i).labels;
    l = regexprep(l, '^EEG[ _\-]*', '', 'ignorecase');
    l = regexprep(l, '[-_ ](REF|LE|AVG)$', '', 'ignorecase');
    EEG.chanlocs(i).labels = strtrim(l);
end
EEG = eeg_checkset(EEG);
end

function EEG = matrix_to_eeg(X, fs, labels)
% Build an EEGLAB structure from a channels x samples matrix.
EEG = eeg_emptyset();
EEG.data = single(X);
EEG.srate = fs;
EEG.nbchan = size(X, 1);
EEG.pnts = size(X, 2);
EEG.trials = 1;
EEG.xmin = 0;
EEG.chanlocs = struct('labels', labels(:)');
EEG = eeg_checkset(EEG);
end

function EEG = select_channels(EEG, cfg)
% Remove non-EEG channels (ECG, EOG, trigger ...) and, optionally, keep only a chosen list.
labels = lower({EEG.chanlocs.labels});
rm = find(ismember(labels, lower(cfg.removeChannels)));
if ~isempty(cfg.keepChannels)
    rm = union(rm, find(~ismember(labels, lower(cfg.keepChannels))));
end
if ~isempty(rm)
    say('Removing %d non-EEG/unwanted channel(s)', numel(rm));
    EEG = pop_select(EEG, 'nochannel', rm);
end
end

function EEG = attach_locations(EEG, cfg)
% Electrode coordinates are required for topographies, ICLabel and interpolation.
if has_locs(EEG.chanlocs), return; end
try
    if ~isempty(cfg.chanlocsFile)
        EEG = pop_chanedit(EEG, 'load', {cfg.chanlocsFile, 'filetype', 'autodetect'});
    else
        f = find_std_elec();
        if isempty(f), say('No standard electrode file found: topographies will be skipped'); return; end
        EEG = pop_chanedit(EEG, 'lookup', f);
    end
catch ME
    say('Could not attach electrode positions (%s): topographies will be skipped', ME.message);
end
end

function f = find_std_elec()
% Standard 10-20/10-05 electrode file shipped with EEGLAB (dipfit plugin); searched once in the whole EEGLAB folder.
persistent cache
if ~isempty(cache), f = cache; return; end
f = which('standard-10-5-cap385.elp');
if isempty(f), f = which('standard_1005.elc'); end
if isempty(f)
    root = fileparts(which('eeglab'));
    for nm = {'standard-10-5-cap385.elp', 'standard_1005.elc', 'standard_1020.elc', 'standard-10-20-elec.elp'}
        d = dir(fullfile(root, '**', nm{1}));
        if ~isempty(d), f = fullfile(d(1).folder, d(1).name); break; end
    end
end
cache = f;
end

function tf = has_locs(cl)
% True if at least 3 channels have coordinates.
tf = isfield(cl, 'theta') && nnz(~cellfun(@isempty, {cl.theta})) >= 3;
end

function idx = pick_channels(EEG, names, maxN)
% Indices of the requested channel labels (case-insensitive); defaults to Fz/Cz/Pz or the first maxN channels.
labels = {EEG.chanlocs.labels};
if isempty(names), names = {'Fz', 'Cz', 'Pz'}; end
idx = [];
for k = 1:numel(names)
    j = find(strcmpi(labels, names{k}), 1);
    if ~isempty(j), idx(end+1) = j; end %#ok<AGROW>
end
if isempty(idx), idx = 1:min(maxN, numel(labels)); end
idx = idx(1:min(numel(idx), max(maxN, 3)));
end

function [P, f] = compute_psd(EEG, cfg)
% Welch power spectral density, channels in columns. Units: uV^2/Hz.
fs = EEG.srate;
win = round(cfg.psdWinSec * fs);
nfft = max(256, 2^nextpow2(win));
[P, f] = pwelch(double(EEG.data(:, :))', hamming(win), round(win / 2), nfft, fs);
keep = f <= max(cfg.psdMaxHz, max(cfg.bandEdges(:)));
P = P(keep, :);
f = f(keep);
end

function [bAbs, bRel] = band_power(P, f, cfg)
% Absolute (uV^2) and relative (%) power per band and channel, by integrating the PSD.
nB = size(cfg.bandEdges, 1);
bAbs = zeros(nB, size(P, 2));
tot = trapz(f(f >= cfg.bandEdges(1, 1) & f <= cfg.bandEdges(end, 2)), P(f >= cfg.bandEdges(1, 1) & f <= cfg.bandEdges(end, 2), :), 1);
for b = 1:nB
    m = f >= cfg.bandEdges(b, 1) & f <= cfg.bandEdges(b, 2);
    bAbs(b, :) = trapz(f(m), P(m, :), 1);
end
bRel = 100 * bAbs ./ tot;
end

function [ep, names] = epoch_conditions(EEG, cfg)
% Cut the continuous data into epochs around the events of each condition.
ep = {}; names = {};
if isempty(EEG.event), say('No events in this file: ERP/TF/classification figures will be skipped'); return; end
types = cellfun(@num2str, {EEG.event.type}, 'UniformOutput', false);
for i = 1:numel(EEG.event), EEG.event(i).type = types{i}; end
cond = cfg.conditions;
if isempty(cond)                                      % auto-detect: the two most frequent event types
    [u, ~, ic] = unique(types);
    cnt = accumarray(ic(:), 1);
    cnt(ismember(lower(u(:)), {'boundary', 'edge'})) = 0;
    [~, ord] = sort(cnt, 'descend');
    ord = ord(cnt(ord) >= cfg.minTrials);
    ord = ord(1:min(2, numel(ord)));
    for k = 1:numel(ord)
        cond(k).name = u{ord(k)}; %#ok<AGROW>
        cond(k).events = u(ord(k));
    end
    if ~isempty(ord)
        say('Auto-detected conditions: %s (set cfg.conditions to choose them yourself)', strjoin(u(ord), ', '));
    end
end
bl = [max(cfg.baselineMs(1), cfg.epochSec(1) * 1000), min(cfg.baselineMs(2), cfg.epochSec(2) * 1000)];
for k = 1:numel(cond)
    try
        E = pop_epoch(EEG, cond(k).events, cfg.epochSec, 'epochinfo', 'yes');
        if bl(2) > bl(1), E = pop_rmbase(E, bl); end                     % subtract baseline mean per channel/trial
        bad = squeeze(max(max(abs(E.data), [], 2), [], 1)) > cfg.epochRejectUV;
        if any(bad), E = pop_select(E, 'notrial', find(bad)); end       % reject epochs with huge amplitudes
        if E.trials < cfg.minTrials
            say('Condition "%s": only %d clean trials (< %d): skipped', cond(k).name, E.trials, cfg.minTrials);
            continue
        end
        ep{end+1} = E; names{end+1} = cond(k).name; %#ok<AGROW>
    catch ME
        say('Condition "%s" could not be epoched: %s', cond(k).name, ME.message);
    end
end
end

function F = extract_features(E, cfg)
% Features per trial = mean amplitude of every channel in consecutive time bins from 0 ms.
t = E.times;
edges = 0:cfg.clf.binMs:t(end);
nBin = numel(edges) - 1;
if nBin < 1, F = []; return; end
D = double(E.data);
X = zeros(E.nbchan, nBin, E.trials);
for b = 1:nBin
    m = t >= edges(b) & t < edges(b + 1);
    X(:, b, :) = mean(D(:, m, :), 2);
end
F = reshape(X, E.nbchan * nBin, E.trials)';           % trials x features
end

function [mu, lo, hi, n, unit] = erp_ci(S, c, ch)
% Mean and 95% CI of the ERP of condition c at selected-channel number ch.
% With >= 2 subjects the CI is across subjects (mean of each subject); with one subject it is across trials.
M = [];
for s = 1:numel(S.subj)
    R = S.subj(s);
    if numel(R.cond) >= c && ~isempty(R.cond(c).erpSel)
        M(end+1, :) = mean(R.cond(c).erpSel(ch, :, :), 3); %#ok<AGROW>
    end
end
unit = 'subjects';
if size(M, 1) < 2
    R = S.ex;
    M = squeeze(R.cond(c).erpSel(ch, :, :))';          % trials x time
    unit = 'trials';
end
n = size(M, 1);
mu = mean(M, 1);
se = std(M, 0, 1) / sqrt(n);
lo = mu - t_crit(n) * se;
hi = mu + t_crit(n) * se;
end

function t = t_crit(n)
% Two-sided 95% critical value (t distribution if available, else 1.96).
if n < 2
    t = 1.96;
else
    df = n - 1;
    x = betaincinv(0.05, df / 2, 0.5);        % inverse of the t-distribution tail via the incomplete beta function (base MATLAB)
    t = sqrt(df * (1 / x - 1));
end
end

function cmap = diverging_map(n)
% Blue - white - red colormap (symmetric around zero) for topographies and ERSP.
if nargin < 1, n = 256; end
half = floor(n / 2);
b = [linspace(0.05, 1, half)', linspace(0.25, 1, half)', linspace(0.65, 1, half)'];
r = [linspace(1, 0.70, n - half)', linspace(1, 0.05, n - half)', linspace(1, 0.10, n - half)'];
cmap = [b; r];
end

function set_clim(ax, lim)
% clim() in new MATLAB, caxis() in old ones.
try
    clim(ax, lim);
catch
    caxis(ax, lim); %#ok<CAXIS>
end
end

function fig = new_fig(cfg)
vis = 'off';
if cfg.showFigures, vis = 'on'; end
fig = figure('Color', 'w', 'Visible', vis, 'Position', [100 100 cfg.figSize(1) cfg.figSize(2)]);
end

function topo(ax, vals, cl, lim, cmap, marks)
% Draw one scalp map using only channels that have coordinates. marks = optional channel numbers to circle.
ii = find(~cellfun(@isempty, {cl.theta}));
axes(ax); %#ok<LAXES>
args = {'maplimits', lim, 'electrodes', 'on', 'style', 'map', 'whitebk', 'on'};
if nargin > 5 && ~isempty(marks)
    [tf, pos] = ismember(marks, ii);
    if any(tf), args = [args, {'emarker2', {pos(tf), 'o', 'k', 7, 1}}]; end
end
topoplot(double(vals(ii)), cl(ii), args{:});
colormap(ax, cmap);
end

function ytxt = pwr_label()
ytxt = 'Power spectral density (dB re 1 \muV^2/Hz)';
end

function save_figure(fig, cfg, fname)
% Save PNG (cfg.dpi) and editable .fig, then close.
png = fullfile(cfg.outDir, [fname '.png']);
try
    exportgraphics(fig, png, 'Resolution', cfg.dpi);
catch
    print(fig, png, '-dpng', sprintf('-r%d', cfg.dpi));
end
savefig(fig, fullfile(cfg.outDir, [fname '.fig']));
if cfg.showFigures, drawnow; else, close(fig); end   % keep on screen if requested
end

function reg = figure_registry()
% key -> file-name label and the function that draws it.
reg = struct('key', {'raw', 'filtered', 'psd_all', 'psd_channels', 'bandpower', 'ica_topo', 'ica_act', 'erp', 'diffwave', ...
    'topomaps', 'tf', 'spectrogram', 'connectivity', 'conditions', 'classification', ...
    'electrodes', 'n3', 'hfo_wave', 'hfo_tf', 'hfo_rate', 'hfo_dist', 'hfo_topo', 'hfo_diff', 'hfo_region', 'hfo_psd', 'hfo_conn', 'hfo_stats', 'hfo_class', ...
    'filtering', 'topo_bands', 'erp_group', 'dipfit', 'biomarkers', 'pipeline'}, ...
    'name', {'RawEEG', 'FilteredVsRaw', 'PSD_AllChannels', 'PSD_PerChannel', 'BandPower', 'ICA_Topographies', 'ICA_Activations', ...
    'ERP_Waveforms', 'ERP_DifferenceWave', 'ERP_Topomaps', 'TimeFrequency_ERSP_ITC', 'Spectrogram', 'Connectivity', ...
    'ConditionComparison', 'Classification', ...
    'ElectrodeMap_10-20', 'N3_SleepIdentification', 'HFO_DetectionWaveforms', 'HFO_TimeFrequency', 'HFO_RateComparison', 'HFO_AmpDurFreq', ...
    'HFO_TopoByGroup', 'HFO_DifferenceMap', 'HFO_Regional', 'PSD_BandPower_Groups', 'Connectivity_Groups', 'Statistics_Summary', ...
    'Classification_FocalVsGeneralized', ...
    'Filtering', 'PowerTopomaps_DeltaThetaAlpha', 'ERP_RippleLocked_Groups', 'DIPFIT_SourceLocalisation', 'Biomarkers', 'Pipeline_DataExtraction'}, ...
    'fcn', {@fig_raw, @fig_filtered, @fig_psd_all, @fig_psd_channels, @fig_bandpower, @fig_ica_topo, @fig_ica_act, @fig_erp, ...
    @fig_diffwave, @fig_topomaps, @fig_tf, @fig_spectrogram, @fig_connectivity, @fig_conditions, @fig_classification, ...
    @fig_electrodes, @fig_n3, @fig_hfo_wave, @fig_hfo_tf, @fig_hfo_rate, @fig_hfo_dist, @fig_hfo_topo, @fig_hfo_diff, @fig_hfo_region, ...
    @fig_hfo_psd, @fig_hfo_conn, @fig_hfo_stats, @fig_hfo_class, ...
    @fig_filtering, @fig_topo_bands, @fig_erp_group, @fig_dipfit, @fig_biomarkers, @fig_pipeline});
end

%% ------------------------------ BUILT-IN STATISTICS (no toolbox needed) ---------------------
function root = locate_eeglab(cfg)
% Find the folder that contains eeglab.m. Returns '' if not found.
if exist('eeglab', 'file') == 2, root = fileparts(which('eeglab')); return; end
home = getenv('USERPROFILE'); if isempty(home), home = getenv('HOME'); end
roots = {cfg.eeglabPath, pwd, fileparts(pwd), 'C:\toolboxes', 'C:\', 'D:\toolboxes', 'D:\', ...
    fullfile(home, 'toolboxes'), fullfile(home, 'Downloads'), fullfile(home, 'Documents'), ...
    fullfile(home, 'Documents', 'MATLAB'), fullfile(home, 'Desktop')};
found = {};
for i = 1:numel(roots)
    r = roots{i};
    if isempty(r) || ~isfolder(r), continue; end
    if isfile(fullfile(r, 'eeglab.m')), found{end+1} = r; end %#ok<AGROW>
    d = dir(fullfile(r, 'eeglab*'));
    d = d([d.isdir]);
    for k = 1:numel(d)
        p1 = fullfile(d(k).folder, d(k).name);
        if isfile(fullfile(p1, 'eeglab.m')), found{end+1} = p1; end %#ok<AGROW>
        d2 = dir(fullfile(p1, 'eeglab*'));            % nested folder from double unzipping
        d2 = d2([d2.isdir]);
        for m = 1:numel(d2)
            p2 = fullfile(d2(m).folder, d2(m).name);
            if isfile(fullfile(p2, 'eeglab.m')), found{end+1} = p2; end %#ok<AGROW>
        end
    end
end
found = unique(found);
if isempty(found), root = ''; else, root = found{end}; end    % last alphabetically = usually the newest version
end

function p = t_test_p(a, b, paired)
% Two-sided p-value of a paired t-test or Welch's t-test using only base MATLAB (incomplete beta function).
a = a(:); b = b(:);
if paired && numel(a) == numel(b)
    d = a - b; n = numel(d);
    t = mean(d) / (std(d) / sqrt(n)); df = n - 1;
else
    va = var(a) / numel(a); vb = var(b) / numel(b);
    t = (mean(a) - mean(b)) / sqrt(va + vb);
    df = (va + vb)^2 / (va^2 / (numel(a) - 1) + vb^2 / (numel(b) - 1));
end
if ~isfinite(t) || ~isfinite(df) || df <= 0, p = NaN; return; end
p = betainc(df / (df + t^2), df / 2, 0.5);
end

function [pred, score] = lda_crossval(X, y, k)
% K-fold cross-validated linear discriminant analysis for two classes (labels 1 and 2).
% Covariance is shrunk towards the identity so it also works when features outnumber trials.
% score > 0 means "class 2". Folds are stratified (each class is spread evenly over the folds).
n = numel(y);
fold = zeros(n, 1);
for c = 1:2
    idx = find(y == c);
    idx = idx(randperm(numel(idx)));
    fold(idx) = mod(0:numel(idx) - 1, k) + 1;
end
pred = zeros(n, 1); score = zeros(n, 1);
for f = 1:k
    tr = fold ~= f; te = ~tr;
    X1 = X(tr & y == 1, :); X2 = X(tr & y == 2, :);
    m1 = mean(X1, 1); m2 = mean(X2, 1);
    Sw = ((size(X1, 1) - 1) * cov(X1) + (size(X2, 1) - 1) * cov(X2)) / (size(X1, 1) + size(X2, 1) - 2);
    p = size(X, 2);
    Sw = Sw + 0.1 * trace(Sw) / p * eye(p);                     % shrinkage regularisation
    w = Sw \ (m2 - m1)';
    b = -0.5 * (m1 + m2) * w + log(size(X2, 1) / size(X1, 1));
    score(te) = X(te, :) * w + b;
end
pred(score > 0) = 2; pred(score <= 0) = 1;
end

function [fpr, tpr, auc] = roc_curve(y, score)
% ROC curve (class 2 = positive) and area under the curve.
[~, ord] = sort(score, 'descend');
pos = (y(ord) == 2);
tpr = [0; cumsum(pos) / max(sum(pos), 1)];
fpr = [0; cumsum(~pos) / max(sum(~pos), 1)];
auc = trapz(fpr, tpr);
end

%% ------------------------------------ FIGURE FUNCTIONS -------------------------------------------
function fig = fig_raw(S, cfg, ~)
% Time-domain raw EEG, stacked channels with a scale bar.
EEG = S.ex.raw;
ch = pick_channels(EEG, cfg.rawChannels, cfg.maxRawChannels);
if isempty(cfg.rawChannels), ch = 1:min(cfg.maxRawChannels, EEG.nbchan); end
i1 = max(1, round(cfg.rawWindowSec(1) * EEG.srate) + 1);
i2 = min(EEG.pnts, round(cfg.rawWindowSec(2) * EEG.srate));
t = (i1:i2) / EEG.srate;
X = double(EEG.data(ch, i1:i2));
X = X - mean(X, 2);                                                    % remove DC offset for display
sp = 4 * median(std(X, 0, 2));
if ~(sp > 0), sp = 1; end
fig = new_fig(cfg); hold on;
n = numel(ch);
for k = 1:n
    plot(t, X(k, :) + (n - k) * sp, 'Color', [0.1 0.1 0.1], 'LineWidth', 0.8);
end
yticks((0:n - 1) * sp);
yticklabels(fliplr({EEG.chanlocs(ch).labels}));
sb = round(sp / 2, 1, 'significant');                                  % scale bar of "nice" length
x0 = t(end) - 0.015 * (t(end) - t(1));
plot([x0 x0], [0 sb], 'r', 'LineWidth', 2);
text(x0, sb / 2, sprintf('%g \\muV  ', sb), 'HorizontalAlignment', 'right', 'Color', 'r', 'FontWeight', 'bold');
xlim([t(1) t(end)]); ylim([-sp, n * sp]);
xlabel('Time (s)'); ylabel('Channel');
title(sprintf('Raw EEG (unfiltered, mean removed), %s, %.0f-%.0f s', S.ex.name, t(1), t(end)), 'Interpreter', 'none');
grid on; hold off;
end

function fig = fig_filtered(S, cfg, ~)
% Same channel and time window: raw vs filtered vs cleaned (time domain) + PSD of the three.
E = {S.ex.raw, S.ex.filt, S.ex.clean};
tags = {'Raw', 'Filtered', 'Cleaned (bad channels + ICA)'};
cols = {[0.5 0.5 0.5], [0 0.45 0.74], [0.85 0.2 0.15]};
lab = {S.ex.clean.chanlocs.labels};
ch = pick_channels(S.ex.clean, cfg.rawChannels, 1);
name = lab{ch(1)};
fig = new_fig(cfg);
tl = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
xs = cell(1, 3);
for k = 1:3
    idx = find(strcmpi({E{k}.chanlocs.labels}, name), 1);
    i1 = max(1, round(cfg.rawWindowSec(1) * E{k}.srate) + 1);
    i2 = min(E{k}.pnts, round(cfg.rawWindowSec(2) * E{k}.srate));
    x = double(E{k}.data(idx, i1:i2));
    xs{k} = double(E{k}.data(idx, :));
    nexttile(tl, 2 * k - 1);
    plot((i1:i2) / E{k}.srate, x - mean(x), 'Color', cols{k});
    ylabel('Amplitude (\muV)');
    title(tags{k});
    xlim([i1 i2] / E{k}.srate); grid on;
    if k < 3, set(gca, 'XTickLabel', []); else, xlabel('Time (s)'); end
end
nexttile(tl, 2, [3 1]); hold on;
for k = 1:3
    win = round(cfg.psdWinSec * E{k}.srate);
    [p, f] = pwelch(xs{k}(:), hamming(win), round(win / 2), max(256, 2^nextpow2(win)), E{k}.srate);
    m = f <= cfg.psdMaxHz;
    plot(f(m), 10 * log10(p(m)), 'Color', cols{k});
end
hold off; grid on;
xlabel('Frequency (Hz)'); ylabel(pwr_label());
title(sprintf('PSD, channel %s', name), 'Interpreter', 'none');
legend(tags, 'Location', 'northeast');
title(tl, sprintf('Raw vs filtered vs cleaned EEG (channel %s)', name), 'Interpreter', 'none', 'FontWeight', 'bold');
end

function fig = fig_psd_all(S, cfg, ~)
% Left: PSD of every channel (example subject) + mean. Right: mean PSD per group of files.
R = S.ex;
fig = new_fig(cfg);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile(tl); hold on;
m = R.f <= cfg.psdMaxHz;
db = 10 * log10(R.psd(m, :));
plot(R.f(m), db, 'Color', [0.6 0.75 0.9], 'LineWidth', 0.7);
h = plot(R.f(m), 10 * log10(R.psdMean(m)), 'k', 'LineWidth', 2);
hold off; grid on;
xlabel('Frequency (Hz)'); ylabel(pwr_label());
title(sprintf('All %d channels, %s', size(R.psd, 2), R.name), 'Interpreter', 'none');
legend(h, 'Mean over channels', 'Location', 'northeast');
nexttile(tl); hold on;
cols = lines(numel(S.groupNames));
hh = []; nm = {};
for g = 1:numel(S.groupNames)
    mem = find([S.subj.group] == g);
    if isempty(mem), continue; end
    M = zeros(nnz(m), numel(mem));
    for i = 1:numel(mem)
        M(:, i) = interp1(S.subj(mem(i)).f, S.subj(mem(i)).psdMean, R.f(m), 'linear', NaN);
    end
    mu = mean(M, 2, 'omitnan');
    if numel(mem) > 1
        se = std(M, 0, 2, 'omitnan') / sqrt(numel(mem));
        fill([R.f(m); flipud(R.f(m))], 10 * log10([max(mu - se, eps); flipud(mu + se)]), cols(g, :), ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    hh(end+1) = plot(R.f(m), 10 * log10(mu), 'Color', cols(g, :), 'LineWidth', 2); %#ok<AGROW>
    nm{end+1} = sprintf('%s (n=%d)', S.groupNames{g}, numel(mem)); %#ok<AGROW>
end
hold off; grid on;
xlabel('Frequency (Hz)'); ylabel(pwr_label());
title('Mean PSD per group (shaded = SEM across files)');
legend(hh, nm, 'Interpreter', 'none', 'Location', 'northeast');
end

function fig = fig_psd_channels(S, cfg, ~)
% One small PSD panel per selected channel, canonical bands shaded.
R = S.ex;
if isempty(cfg.psdChannels), ch = 1:min(12, numel(R.labels)); else, ch = pick_channels(R.clean, cfg.psdChannels, 12); end
n = numel(ch);
nc = ceil(sqrt(n)); nr = ceil(n / nc);
m = R.f <= cfg.psdMaxHz;
db = 10 * log10(R.psd(m, ch));
yl = [floor(min(db(:))), ceil(max(db(:)))];
cols = lines(size(cfg.bandEdges, 1));
fig = new_fig(cfg);
tl = tiledlayout(nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:n
    ax = nexttile(tl); hold(ax, 'on');
    hp = gobjects(1, size(cfg.bandEdges, 1));
    for b = 1:size(cfg.bandEdges, 1)
        hp(b) = patch(ax, cfg.bandEdges(b, [1 2 2 1]), yl([1 1 2 2]), cols(b, :), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    end
    plot(ax, R.f(m), db(:, k), 'k', 'LineWidth', 1.2);
    ylim(ax, yl); xlim(ax, [0 cfg.psdMaxHz]); grid(ax, 'on');
    title(ax, R.labels{ch(k)}, 'Interpreter', 'none');
    if k == 1, legend(ax, hp, cfg.bandNames, 'Location', 'northeast', 'FontSize', 8); end
end
xlabel(tl, 'Frequency (Hz)'); ylabel(tl, pwr_label());
title(tl, 'Power spectral density per channel (shaded = frequency bands)', 'FontWeight', 'bold');
end

function fig = fig_bandpower(S, cfg, ~)
% Relative and absolute band power; error bars = SEM across files (or across channels if one file per group).
nB = numel(cfg.bandNames); nG = numel(S.groupNames);
Yr = nan(nB, nG); Er = nan(nB, nG); Ya = nan(nB, nG); Ea = nan(nB, nG);
for g = 1:nG
    mem = find([S.subj.group] == g);
    if isempty(mem), continue; end
    if numel(mem) > 1
        A = cell2mat(arrayfun(@(i) mean(S.subj(i).bandAbs, 2), mem(:)', 'UniformOutput', false));
        Rr = cell2mat(arrayfun(@(i) mean(S.subj(i).bandRel, 2), mem(:)', 'UniformOutput', false));
        Ya(:, g) = mean(A, 2); Ea(:, g) = std(A, 0, 2) / sqrt(numel(mem));
        Yr(:, g) = mean(Rr, 2); Er(:, g) = std(Rr, 0, 2) / sqrt(numel(mem));
    else
        A = S.subj(mem).bandAbs; Rr = S.subj(mem).bandRel;
        Ya(:, g) = mean(A, 2); Ea(:, g) = std(A, 0, 2) / sqrt(size(A, 2));
        Yr(:, g) = mean(Rr, 2); Er(:, g) = std(Rr, 0, 2) / sqrt(size(Rr, 2));
    end
end
fig = new_fig(cfg);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    if p == 1, Y = Yr; E = Er; yl = 'Relative band power (% of total 1-45 Hz)'; else, Y = Ya; E = Ea; yl = 'Absolute band power (\muV^2)'; end
    b = bar(ax, Y, 'grouped');
    gw = min(0.8, nG / (nG + 1.5));
    for g = 1:nG
        x = (1:nB) - gw / 2 + (2 * g - 1) * gw / (2 * nG);
        errorbar(ax, x, Y(:, g), E(:, g), 'k', 'LineStyle', 'none', 'CapSize', 6);
    end
    set(ax, 'XTick', 1:nB, 'XTickLabel', cfg.bandNames);
    if p == 2, set(ax, 'YScale', 'log'); end
    ylabel(yl); xlabel('Frequency band'); grid on;
    if p == 1, legend(b, S.groupNames, 'Interpreter', 'none', 'Location', 'northeast'); end
end
title(tl, sprintf('Band power (mean over channels; bars = mean, whiskers = SEM; n = %d file(s))', numel(S.subj)), 'FontWeight', 'bold');
end

function fig = fig_ica_topo(S, cfg, ~)
% Scalp map of every ICA component; ICLabel class and probability in the title; removed components in red.
I = S.ex.ica;
if isempty(I) || ~has_locs(I.chanlocs), disp('   ICA topographies need ICA and electrode positions: skipped.'); fig = []; return; end
n = size(I.winv, 2);
nc = ceil(sqrt(n * 1.6)); nr = ceil(n / nc);
cls = {'Brain', 'Muscle', 'Eye', 'Heart', 'LineNoise', 'ChanNoise', 'Other'};
fig = new_fig(cfg);
tl = tiledlayout(nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
cmap = diverging_map(256);
for k = 1:n
    ax = nexttile(tl);
    w = I.winv(:, k);
    L = max(abs(w));
    topo(ax, w, I.chanlocs, [-L L], cmap);
    if ~isempty(I.classes)
        [pm, im] = max(I.classes(k, :));
        t = sprintf('IC%d: %s %.0f%%', k, cls{im}, 100 * pm);
    else
        t = sprintf('IC%d', k);
    end
    if ismember(k, I.rejected), title(ax, t, 'Color', 'r', 'FontSize', 9); else, title(ax, t, 'FontSize', 9); end
end
title(tl, 'ICA component topographies (red = removed; colour scale normalised per component, a.u.)', 'FontWeight', 'bold');
end

function fig = fig_ica_act(S, cfg, ~)
% Time courses of the first ICA components.
I = S.ex.ica;
if isempty(I), disp('   No ICA result for the example subject: skipped.'); fig = []; return; end
n = size(I.act, 1);
A = I.act ./ max(std(I.act, 0, 2), eps);                 % normalise each component to unit SD for display
fig = new_fig(cfg); hold on;
for k = 1:n
    c = [0.1 0.1 0.1];
    if ismember(k, I.rejected), c = [0.85 0.1 0.1]; end
    plot(I.times, A(k, :) / 4 + (n - k), 'Color', c, 'LineWidth', 0.8);
end
yticks(0:n - 1); yticklabels(arrayfun(@(k) sprintf('IC%d', k), n:-1:1, 'UniformOutput', false));
xlim([I.times(1) I.times(end)]); ylim([-0.7 n]);
xlabel('Time (s)'); ylabel('Independent component (each scaled to unit SD)');
title('ICA component activations (red = removed as artefact)');
grid on; hold off;
end

function fig = fig_erp(S, cfg, ~)
% ERP per condition at the chosen channels with 95% confidence bands.
if isempty(S.ex.cond), disp('   No epochs/conditions: ERP figure skipped.'); fig = []; return; end
nC = numel(S.ex.cond);
nCh = numel(S.ex.erpLabels);
t = S.ex.times;
cols = lines(nC);
fig = new_fig(cfg);
tl = tiledlayout(1, nCh, 'TileSpacing', 'compact', 'Padding', 'compact');
unit = '';
for ch = 1:nCh
    ax = nexttile(tl); hold(ax, 'on'); hh = gobjects(1, nC);
    for c = 1:nC
        [mu, lo, hi, n, unit] = erp_ci(S, c, ch);
        fill(ax, [t, fliplr(t)], [lo, fliplr(hi)], cols(c, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        hh(c) = plot(ax, t, mu, 'Color', cols(c, :), 'LineWidth', 2, 'DisplayName', sprintf('%s (n=%d %s)', S.ex.cond(c).name, n, unit));
    end
    xline(ax, 0, 'k--', 'HandleVisibility', 'off'); yline(ax, 0, 'k:', 'HandleVisibility', 'off');
    if cfg.negativeUp, set(ax, 'YDir', 'reverse'); end
    xlim(ax, [t(1) t(end)]); grid(ax, 'on');
    title(ax, S.ex.erpLabels{ch}, 'Interpreter', 'none');
    if ch == 1, legend(ax, hh, 'Interpreter', 'none', 'Location', 'best', 'FontSize', 9); end
end
xlabel(tl, 'Time relative to event (ms)'); ylabel(tl, 'Amplitude (\muV)');
title(tl, sprintf('Event-related potentials (mean, shaded = 95%% CI across %s)', unit), 'FontWeight', 'bold');
end

function fig = fig_diffwave(S, cfg, ~)
% Difference wave (condition 1 minus condition 2) with 95% CI.
if numel(S.ex.cond) < 2, disp('   Need two conditions for a difference wave: skipped.'); fig = []; return; end
nCh = numel(S.ex.erpLabels);
t = S.ex.times;
fig = new_fig(cfg);
tl = tiledlayout(1, nCh, 'TileSpacing', 'compact', 'Padding', 'compact');
unit = 'trials';
for ch = 1:nCh
    ax = nexttile(tl); hold(ax, 'on');
    D = [];
    for s = 1:numel(S.subj)                                    % subject-level differences if several subjects
        R = S.subj(s);
        if numel(R.cond) >= 2 && ~isempty(R.cond(1).erpSel) && ~isempty(R.cond(2).erpSel)
            D(end+1, :) = mean(R.cond(1).erpSel(ch, :, :), 3) - mean(R.cond(2).erpSel(ch, :, :), 3); %#ok<AGROW>
        end
    end
    if size(D, 1) >= 2
        unit = 'subjects';
        n = size(D, 1); mu = mean(D, 1); se = std(D, 0, 1) / sqrt(n); cr = t_crit(n);
    else                                                       % single subject: Welch-type SE across trials
        unit = 'trials';
        A = squeeze(S.ex.cond(1).erpSel(ch, :, :))'; B = squeeze(S.ex.cond(2).erpSel(ch, :, :))';
        mu = mean(A, 1) - mean(B, 1);
        se = sqrt(var(A, 0, 1) / size(A, 1) + var(B, 0, 1) / size(B, 1));
        n = min(size(A, 1), size(B, 1)); cr = 1.96;
    end
    fill(ax, [t, fliplr(t)], [mu - cr * se, fliplr(mu + cr * se)], [0.85 0.2 0.15], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    plot(ax, t, mu, 'Color', [0.85 0.2 0.15], 'LineWidth', 2);
    xline(ax, 0, 'k--'); yline(ax, 0, 'k:');
    if cfg.negativeUp, set(ax, 'YDir', 'reverse'); end
    xlim(ax, [t(1) t(end)]); grid(ax, 'on');
    title(ax, sprintf('%s (n=%d %s)', S.ex.erpLabels{ch}, n, unit), 'Interpreter', 'none');
end
xlabel(tl, 'Time relative to event (ms)'); ylabel(tl, 'Amplitude difference (\muV)');
title(tl, sprintf('Difference wave: %s minus %s (shaded = 95%% CI)', S.ex.cond(1).name, S.ex.cond(2).name), 'Interpreter', 'none', 'FontWeight', 'bold');
end

function fig = fig_topomaps(S, cfg, ~)
% Scalp maps of the ERP (and the difference) at chosen latencies.
if isempty(S.ex.cond) || ~has_locs(S.ex.chanlocs), disp('   Need epochs and electrode positions: topomaps skipped.'); fig = []; return; end
nC = numel(S.ex.cond);
cl = S.ex.chanlocs; t = S.ex.times; nT = numel(cfg.topoTimesMs);
nCh = numel(cl);
G = nan(nCh, numel(t), nC);                                      % grand average over subjects with the same channel count
for c = 1:nC
    A = [];
    for s = 1:numel(S.subj)
        R = S.subj(s);
        if numel(R.cond) >= c && ~isempty(R.cond(c).erpAll) && size(R.cond(c).erpAll, 1) == nCh
            A = cat(3, A, R.cond(c).erpAll);
        end
    end
    G(:, :, c) = mean(A, 3);
end
nR = nC + double(nC >= 2);
V = nan(nCh, nT, nR);
for k = 1:nT
    m = t >= cfg.topoTimesMs(k) - cfg.topoWinMs / 2 & t <= cfg.topoTimesMs(k) + cfg.topoWinMs / 2;
    for c = 1:nC, V(:, k, c) = mean(G(:, m, c), 2); end
    if nC >= 2, V(:, k, nR) = V(:, k, 1) - V(:, k, 2); end
end
L = max(abs(V(:)), [], 'omitnan');
cmap = diverging_map(256);
fig = new_fig(cfg);
tl = tiledlayout(nR, nT, 'TileSpacing', 'compact', 'Padding', 'compact');
rowNames = {S.ex.cond.name};
if nC >= 2, rowNames{end+1} = sprintf('%s - %s', S.ex.cond(1).name, S.ex.cond(2).name); end
for r = 1:nR
    for k = 1:nT
        ax = nexttile(tl);
        topo(ax, V(:, k, r), cl, [-L L], cmap);
        if r == 1, title(ax, sprintf('%d ms', cfg.topoTimesMs(k))); end
        if k == 1
            text(ax, -0.7, 0, rowNames{r}, 'Clipping', 'off', 'Rotation', 90, 'HorizontalAlignment', 'center', 'Interpreter', 'none', 'FontWeight', 'bold');
        end
    end
end
cb = colorbar(ax, 'eastoutside'); cb.Layout.Tile = 'east'; cb.Label.String = 'Amplitude (\muV)';
title(tl, sprintf('ERP scalp topographies (mean over +/-%g ms)', cfg.topoWinMs / 2), 'FontWeight', 'bold');
end

function fig = fig_tf(S, cfg, dep)
% ERSP (dB change from baseline) and inter-trial coherence for each condition at one channel.
if isempty(S.ex.ep) || ~dep.newtimef, disp('   Need epochs and EEGLAB newtimef: ERSP/ITC skipped.'); fig = []; return; end
nC = numel(S.ex.ep);
name = cfg.tf.channel;
if isempty(name), name = S.ex.erpLabels{1}; end
ers = cell(1, nC); itc = cell(1, nC);
for c = 1:nC
    E = S.ex.ep{c};
    ch = find(strcmpi({E.chanlocs.labels}, name), 1);
    if isempty(ch), ch = 1; name = E.chanlocs(1).labels; end
    if E.trials < 5, disp('   Fewer than 5 trials: ERSP skipped.'); fig = []; return; end
    bl = [max(cfg.baselineMs(1), E.xmin * 1000), min(cfg.baselineMs(2), E.xmax * 1000)];
    % The wavelet window (cycles / frequency) must fit inside the epoch. A short epoch therefore needs
    % a higher lowest frequency: use at most half the epoch length for the longest window.
    epochSec = E.pnts / E.srate;
    fmin = max(cfg.tf.freqs(1), ceil(cfg.tf.cycles(1) / (0.5 * epochSec)));
    fmax = max(cfg.tf.freqs(2), fmin + 5);
    if c == 1 && fmin > cfg.tf.freqs(1)
        fprintf('   Epoch is %.2f s long: lowest ERSP frequency raised from %g to %g Hz.\n', epochSec, cfg.tf.freqs(1), fmin);
    end
    nf = min(cfg.tf.nfreqs, max(10, round(fmax - fmin)));
    [ers{c}, it, ~, tms, fq] = newtimef(double(squeeze(E.data(ch, :, :))), E.pnts, [E.xmin E.xmax] * 1000, E.srate, cfg.tf.cycles, ...
        'freqs', [fmin fmax], 'nfreqs', nf, 'timesout', cfg.tf.timesOut, 'baseline', NaN, ...
        'plotersp', 'off', 'plotitc', 'off', 'verbose', 'off', 'padratio', 2);
    % Baseline removal done here (newtimef drops early time points, so its own baseline can be empty)
    b = tms >= bl(1) & tms <= bl(2);
    if ~any(b), b = tms <= 0; end
    if ~any(b), b = true(size(tms)); end
    ers{c} = ers{c} - mean(ers{c}(:, b), 2);
    itc{c} = abs(it);
end
L = max(cellfun(@(x) max(abs(x(:))), ers));
fig = new_fig(cfg);
tl = tiledlayout(nC, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for c = 1:nC
    ax = nexttile(tl);
    imagesc(ax, tms, fq, ers{c}); axis(ax, 'xy'); colormap(ax, diverging_map(256)); set_clim(ax, [-L L]);
    xline(ax, 0, 'k--'); ylabel(ax, 'Frequency (Hz)');
    title(ax, sprintf('ERSP - %s', S.ex.cond(c).name), 'Interpreter', 'none');
    if c == nC, xlabel(ax, 'Time (ms)'); end
    cb = colorbar(ax); cb.Label.String = 'ERSP (dB)';
    ax = nexttile(tl);
    imagesc(ax, tms, fq, itc{c}); axis(ax, 'xy'); colormap(ax, parula(256));
    xline(ax, 0, 'w--');
    title(ax, sprintf('ITC - %s', S.ex.cond(c).name), 'Interpreter', 'none');
    if c == nC, xlabel(ax, 'Time (ms)'); end
    cb = colorbar(ax); cb.Label.String = 'ITC (0-1)';
end
title(tl, sprintf('Time-frequency analysis at %s (ERSP and inter-trial coherence)', name), 'Interpreter', 'none', 'FontWeight', 'bold');
end

function fig = fig_spectrogram(S, cfg, ~)
% Spectrogram of one channel of the continuous cleaned recording.
E = S.ex.clean;
name = cfg.tf.channel;
if isempty(name), name = E.chanlocs(1).labels; end
ch = find(strcmpi({E.chanlocs.labels}, name), 1);
if isempty(ch), ch = 1; name = E.chanlocs(1).labels; end
x = double(E.data(ch, 1:min(E.pnts, round(cfg.specMaxSec * E.srate))));
win = round(cfg.specWindowSec * E.srate);
[~, f, t, ps] = spectrogram(x, hamming(win), round(0.9 * win), max(256, 2^nextpow2(win)), E.srate);
m = f <= cfg.psdMaxHz;
fig = new_fig(cfg);
imagesc(t, f(m), 10 * log10(ps(m, :)));
axis xy; colormap(parula(256));
cb = colorbar; cb.Label.String = 'Power (dB re 1 \muV^2/Hz)';
xlabel('Time (s)'); ylabel('Frequency (Hz)');
title(sprintf('Spectrogram, channel %s (%g s window)', name, cfg.specWindowSec), 'Interpreter', 'none');
end

function fig = fig_connectivity(S, cfg, ~)
% Channel-by-channel correlation (or alpha-band coherence) matrix.
E = S.ex.clean;
X = double(E.data(:, 1:min(E.pnts, round(cfg.conn.maxSec * E.srate))))';
n = E.nbchan;
if strcmpi(cfg.conn.method, 'coh')
    win = round(2 * E.srate);
    C = eye(n);
    for i = 1:n
        for j = i + 1:n
            [c, f] = mscohere(X(:, i), X(:, j), hamming(win), round(win / 2), max(256, 2^nextpow2(win)), E.srate);
            C(i, j) = mean(c(f >= cfg.conn.band(1) & f <= cfg.conn.band(2))); C(j, i) = C(i, j);
        end
    end
    lim = [0 1]; cm = parula(256);
    ttl = sprintf('Magnitude-squared coherence (%g-%g Hz)', cfg.conn.band);
    cbl = 'Coherence (0-1)';
else
    C = corrcoef(X);
    lim = [-1 1]; cm = diverging_map(256);
    ttl = 'Pearson correlation between channels';
    cbl = 'Correlation coefficient (r)';
end
fig = new_fig(cfg);
imagesc(C); axis image; colormap(cm); set_clim(gca, lim);
cb = colorbar; cb.Label.String = cbl;
step = max(1, ceil(n / 40));
set(gca, 'XTick', 1:step:n, 'XTickLabel', {E.chanlocs(1:step:n).labels}, 'YTick', 1:step:n, 'YTickLabel', {E.chanlocs(1:step:n).labels}, ...
    'TickLabelInterpreter', 'none');
xtickangle(90);
xlabel('Channel'); ylabel('Channel');
title(sprintf('%s (%s)', ttl, S.ex.name), 'Interpreter', 'none');
end

function fig = fig_conditions(S, cfg, dep)
% Mean amplitude in a time window per condition and channel, with 95% CI, individual points and t-test.
if numel(S.ex.cond) < 2, disp('   Need two conditions: comparison skipped.'); fig = []; return; end
nCh = numel(S.ex.erpLabels); nC = numel(S.ex.cond);
t = S.ex.times; w = t >= cfg.compWinMs(1) & t <= cfg.compWinMs(2);
Mu = zeros(nCh, nC); Lo = Mu; Hi = Mu; P = nan(nCh, 1);
obs = cell(nCh, nC); paired = false;
for ch = 1:nCh
    for c = 1:nC
        v = [];
        for s = 1:numel(S.subj)
            R = S.subj(s);
            if numel(R.cond) >= c && ~isempty(R.cond(c).erpSel), v(end+1, 1) = mean(mean(R.cond(c).erpSel(ch, w, :), 2), 3); end %#ok<AGROW>
        end
        if numel(v) < 2                                          % one subject: use single trials as observations
            v = squeeze(mean(S.ex.cond(c).erpSel(ch, w, :), 2));
            paired = false;
        else
            paired = true;
        end
        obs{ch, c} = v(:);
        n = numel(v); Mu(ch, c) = mean(v); se = std(v) / sqrt(n);
        Lo(ch, c) = Mu(ch, c) - t_crit(n) * se; Hi(ch, c) = Mu(ch, c) + t_crit(n) * se;
    end
    P(ch) = t_test_p(obs{ch, 1}, obs{ch, 2}, paired);
end
fig = new_fig(cfg); hold on;
if nCh == 1, b = bar([Mu; nan(1, nC)], 'grouped'); xlim([0.4 1.6]); else, b = bar(Mu, 'grouped'); end
gw = min(0.8, nC / (nC + 1.5));
for c = 1:nC
    x = (1:nCh) - gw / 2 + (2 * c - 1) * gw / (2 * nC);
    errorbar(x, Mu(:, c), Mu(:, c) - Lo(:, c), Hi(:, c) - Mu(:, c), 'k', 'LineStyle', 'none', 'CapSize', 8);
    for ch = 1:nCh
        v = obs{ch, c};
        scatter(x(ch) + 0.04 * randn(size(v)), v, 14, 'k', 'filled', 'MarkerFaceAlpha', 0.25, 'HandleVisibility', 'off');
    end
end
for ch = 1:nCh
    if ~isnan(P(ch))
        text(ch, max(Hi(ch, :)) + 0.05 * (max(Hi(:)) - min(Lo(:))), sprintf('p = %.3g', P(ch)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
end
set(gca, 'XTick', 1:nCh, 'XTickLabel', S.ex.erpLabels, 'TickLabelInterpreter', 'none');
legend(b, {S.ex.cond.name}, 'Interpreter', 'none', 'Location', 'best');
xlabel('Channel'); ylabel(sprintf('Mean amplitude %d-%d ms (\\muV)', cfg.compWinMs(1), cfg.compWinMs(2)));
if paired, u = 'subjects (paired t-test)'; else, u = 'single trials (Welch t-test)'; end
title(sprintf('Condition comparison (bars = mean, whiskers = 95%% CI, dots = %s)', u));
grid on; hold off;
end

function fig = fig_classification(S, cfg, dep)
% Cross-validated linear discriminant classifier on ERP-window features: confusion matrix + ROC.
a = cfg.clf.cond(1); b = cfg.clf.cond(2);
X = []; y = [];
for s = 1:numel(S.subj)
    R = S.subj(s);
    if numel(R.cond) >= max(a, b) && ~isempty(R.cond(a).feat) && ~isempty(R.cond(b).feat)
        Fa = R.cond(a).feat; Fb = R.cond(b).feat;
        if ~isempty(X) && size(Fa, 2) ~= size(X, 2), continue; end    % different channel/time layout: skip this subject
        X = [X; Fa; Fb]; y = [y; ones(size(Fa, 1), 1); 2 * ones(size(Fb, 1), 1)]; %#ok<AGROW>
    end
end
if numel(y) < 20 || min(histcounts(y, 1:3)) < cfg.clf.kfold
    disp('   Too few trials for cross-validated classification: skipped.'); fig = []; return;
end
sd = std(X, 0, 1); sd(sd == 0) = 1;
X = (X - mean(X, 1)) ./ sd;                                          % z-score every feature
rng(1, 'twister');                                                              % reproducible fold split
[pred, score] = lda_crossval(X, y, cfg.clf.kfold);       % cross-validated regularised linear discriminant
C = accumarray([y, pred], 1, [2 2]);                      % confusion matrix: rows = true class, columns = predicted class
[fpr, tpr, auc] = roc_curve(y, score);
acc = mean(pred == y);
fig = new_fig(cfg);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
Cn = 100 * C ./ sum(C, 2);
imagesc(ax, Cn); colormap(ax, parula(256)); set_clim(ax, [0 100]); axis(ax, 'image');
for i = 1:2
    for j = 1:2
        text(ax, j, i, sprintf('%d\n(%.1f%%)', C(i, j), Cn(i, j)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', ...
            'Color', 'w', 'FontSize', cfg.fontSize + 2);
    end
end
set(ax, 'XTick', 1:2, 'XTickLabel', {S.ex.cond([a b]).name}, 'YTick', 1:2, 'YTickLabel', {S.ex.cond([a b]).name}, 'TickLabelInterpreter', 'none');
xlabel(ax, 'Predicted class'); ylabel(ax, 'True class');
cbar = colorbar(ax); cbar.Label.String = 'Row-normalised (%)';
title(ax, sprintf('Confusion matrix (accuracy %.1f%%)', 100 * acc));
ax = nexttile(tl); hold(ax, 'on');
plot(ax, fpr, tpr, 'Color', [0.85 0.2 0.15], 'LineWidth', 2);
plot(ax, [0 1], [0 1], 'k--');
axis(ax, 'square'); xlim(ax, [0 1]); ylim(ax, [0 1]); grid(ax, 'on');
xlabel(ax, 'False positive rate (1 - specificity)'); ylabel(ax, 'True positive rate (sensitivity)');
legend(ax, {sprintf('LDA (AUC = %.2f)', auc), 'Chance'}, 'Location', 'southeast');
title(ax, 'ROC curve');
title(tl, sprintf('%d-fold cross-validated classification: %s vs %s (n = %d trials)', cfg.clf.kfold, S.ex.cond(a).name, S.ex.cond(b).name, numel(y)), ...
    'Interpreter', 'none', 'FontWeight', 'bold');
end

%% ------------------------------ EPILEPSY / HFO MODULE (figures 16-28) ------------------------
function g = assign_group(file, cfg)
% Group number (index into cfg.groupPatterns) of a file, or 0 if nothing matches.
% Looked up in: the file name, then the participants table (cfg.groupFile), then the folder name.
if isempty(cfg.groupPatterns), g = 1; return; end
[folder, base, ext] = fileparts(file);
tk = regexp(file, 'sub-(\d+)', 'tokens', 'once');
if ~isempty(cfg.generalizedIds) && ~isempty(tk)
    g = 1 + double(ismember(str2double(tk{1}), cfg.generalizedIds));   % 1 = focal, 2 = generalized
    return
end
cands = {lower([base ext])};
if ~isempty(cfg.groupFile) && isfile(cfg.groupFile)
    try
        if endsWith(lower(cfg.groupFile), '.csv'), dl = ','; else, dl = '\t'; end
        T = readtable(cfg.groupFile, 'FileType', 'text', 'Delimiter', dl, 'TextType', 'string');
        ids = string(T{:, 1});
        for i = 1:numel(ids)
            if strlength(ids(i)) == 0, continue; end
            pat = ['(^|[^a-z0-9])' regexptranslate('escape', lower(char(ids(i)))) '($|[^a-z0-9])'];
            if ~isempty(regexp(lower(base), pat, 'once'))
                col = cfg.groupColumn;
                if isempty(col)      % auto: first column whose text mentions one of the group words
                    for cc = 2:width(T)
                        tx = lower(string(T{:, cc}));
                        if any(cellfun(@(p) any(contains(tx, lower(p))), cfg.groupPatterns)), col = T.Properties.VariableNames{cc}; break; end
                    end
                end
                if ~isempty(col), cands{end+1} = lower(char(string(T.(col)(i)))); end %#ok<AGROW>
                break
            end
        end
    catch ME
        say('Could not read cfg.groupFile (%s)', ME.message);
    end
end
cands{end+1} = lower(folder);
g = 0;
for c = 1:numel(cands)
    for k = 1:numel(cfg.groupPatterns)
        if contains(cands{c}, lower(cfg.groupPatterns{k})), g = k; return; end
    end
end
end

function k = hfo_keys()
% Figure keys that need the HFO/N3 analysis (the electrode map does not).
k = {'n3', 'hfo_wave', 'hfo_tf', 'hfo_rate', 'hfo_dist', 'hfo_topo', 'hfo_diff', 'hfo_region', 'hfo_psd', 'hfo_conn', 'hfo_stats', 'hfo_class', 'topo_bands', 'erp_group', 'biomarkers', 'pipeline'};
end

function H = new_hfo()
% Template: every file shares identical fields (needed for a struct array).
H = struct('name', '', 'group', 0, 'fs', 0, 'labels', {{}}, 'chanlocs', [], 'n3min', 0, 'n3source', '', ...
    'epochSw', [], 'epochN3', [], 'segChan', '', 'segT', [], 'segY', [], ...
    'evCh', [], 'evT', [], 'evAmp', [], 'evDur', [], 'evFreq', [], 'rate', [], ...
    'snip', [], 'f', [], 'psd', [], 'coh', [], 'envcorr', [], 'lock', [], 'lockT', [], 'nLock', 0);
end

function [mask, H] = n3_mask(EEG, cfg, H, file, fsRaw)
% Where is N3 sleep?  1) sleep-stage annotations in the file; 2) otherwise the AASM slow-wave rule on a frontal channel.
fs = EEG.srate; n = EEG.pnts;
epN = round(cfg.n3.epochSec * fs);
labs = {EEG.chanlocs.labels};
ch = [];
for nm = {'F3', 'F4', 'Fz', 'C3', 'C4', 'Cz'}
    j = find(strcmpi(labs, nm{1}), 1);
    if ~isempty(j), ch = j; break; end
end
if isempty(ch), ch = 1; end
H.segChan = labs{ch};
% slow-wave activity (0.5-2 Hz, peak-to-peak > cfg.n3.swAmpUV) in every 1-s window, summarised per epoch
q = max(1, round(fs / 100));
x = double(EEG.data(ch, :));
if q > 1, xd = resample(x, 1, q); else, xd = x; end
fs2 = fs / q;
[z, p, k] = butter(2, [0.5 2] / (fs2 / 2), 'bandpass'); [sos, g] = zp2sos(z, p, k);
xs = filtfilt(sos, g, xd(:));
w = round(fs2);
nW = floor(numel(xs) / w);
Wm = reshape(xs(1:nW * w), w, nW);
p2p = (max(Wm, [], 1) - min(Wm, [], 1))';
winPerEp = round(cfg.n3.epochSec);
nEp = min(floor(nW / winPerEp), floor(n / epN));
epochSw = mean(reshape(p2p(1:nEp * winPerEp) > cfg.n3.swAmpUV, winPerEp, nEp), 1);
mask = false(1, n); src = '';
% 0) BIDS derivatives (ds003555): DataIntervals.tsv lists the expert-scored N3 intervals as sample indices of the raw recording
try
    ik = strfind(file, 'sub-'); sub = regexp(file(ik(end):end), '^sub-\d+', 'match', 'once');
    dfile = fullfile(file(1:ik(1) - 1), 'derivatives', sub, 'ses-01', 'eeg', 'DataIntervals.tsv');
    if isfile(dfile)
        T = readtable(dfile, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
        r = find(strcmpi(strtrim(T.SleepStage), 'N3'));
        for q3 = r(:)'
            a = max(1, round(T.StartInd(q3) * fs / fsRaw) + 1); b = min(n, round(T.EndInd(q3) * fs / fsRaw));
            mask(a:b) = true;
        end
        if any(mask), src = 'expert N3 scoring (derivatives/DataIntervals.tsv)'; end
    end
catch ME
    say('   Could not read DataIntervals.tsv (%s): trying other N3 sources.', ME.message);
end
if ~any(mask) && ~isempty(EEG.event)
    types = lower(cellfun(@num2str, {EEG.event.type}, 'UniformOutput', false));
    isN3 = false(size(types));
    for pp = 1:numel(cfg.n3.patterns), isN3 = isN3 | contains(types, lower(cfg.n3.patterns{pp})); end
    for e = find(isN3)
        a = round(EEG.event(e).latency);
        d = NaN;
        if isfield(EEG.event, 'duration') && ~isempty(EEG.event(e).duration), d = double(EEG.event(e).duration); end
        if ~isfinite(d) || d <= 0, d = epN; elseif d < 100, d = d * fs; end   % EEGLAB durations are in samples
        mask(max(1, a):min(n, a + round(d) - 1)) = true;
    end
    if any(mask), src = 'sleep-stage annotations in the file'; end
end
if ~any(mask)
    for e = find(epochSw >= cfg.n3.swFraction)
        mask((e - 1) * epN + 1:e * epN) = true;
    end
    if any(mask)
        src = sprintf('automatic: >= %d%% of 1-s windows with slow waves > %d uV (AASM rule)', round(100 * cfg.n3.swFraction), cfg.n3.swAmpUV);
    end
end
if ~any(mask) && cfg.n3.fallbackAll
    mask(:) = true; src = 'NO N3 FOUND - whole recording used';
    say('   WARNING: no N3 sleep found (no annotation, no slow-wave epochs): the whole recording is used.');
end
H.n3source = src;
H.epochSw = epochSw;
epMask = mean(reshape(mask(1:nEp * epN), epN, nEp), 1) > 0.5;
H.epochN3 = epMask;
% example 30-s EEG segment from the middle of the N3 epochs (filtered 0.5-35 Hz, shown at ~100 Hz)
idx = find(epMask);
if isempty(idx), e = 1; else, e = idx(ceil(numel(idx) / 2)); end
i1 = (e - 1) * winPerEp * w + 1; i2 = min(numel(xd), e * winPerEp * w);
[z, p, k] = butter(2, [0.5 35] / (fs2 / 2), 'bandpass'); [sos, g] = zp2sos(z, p, k);
y = filtfilt(sos, g, xd(:));
H.segY = y(i1:i2)';
H.segT = (0:numel(H.segY) - 1) / fs2;
end

function H = hfo_subject(file, cfg, dep, sIdx)
% One file: N3 blocks -> ripple-band (80-250 Hz) detection -> events, rates, snippets, N3 PSD and connectivity.
H = new_hfo();
[~, H.name] = fileparts(file);
H.group = assign_group(file, cfg);
say('--- HFO/N3: file %d (%s) ---', sIdx, H.name);
EEG = load_dataset(file, cfg, dep);
EEG = select_channels(EEG, cfg);
EEG = attach_locations(EEG, cfg);
if EEG.srate < cfg.hfo.minFs
    say('   Sampling rate %.0f Hz is below %g Hz: ripples (80-250 Hz) cannot be analysed in this file (skipped).', EEG.srate, cfg.hfo.minFs);
    H = []; return
end
fsRaw = EEG.srate;                                    % original sampling rate (N3 indices in DataIntervals.tsv refer to it)
if EEG.srate > cfg.hfo.maxFs, EEG = pop_resample(EEG, cfg.hfo.maxFs); end
EEG = eeg_checkset(EEG);
fs = EEG.srate; nCh = EEG.nbchan;
H.fs = fs; H.labels = {EEG.chanlocs.labels}; H.chanlocs = EEG.chanlocs;
say('   %d channels, %.0f Hz, %.1f min', nCh, fs, EEG.pnts / fs / 60);

% (a) N3 blocks (contiguous runs of N3, at least cfg.hfo.minSegSec long)
[mask, H] = n3_mask(EEG, cfg, H, file, fsRaw);
d = diff([0 mask 0]);
bs = find(d == 1); be = find(d == -1) - 1;
keep = (be - bs + 1) >= round(cfg.hfo.minSegSec * fs);
bs = bs(keep); be = be(keep);
if isempty(bs)
    say('   No N3 block longer than %g s: HFO analysis skipped for this file.', cfg.hfo.minSegSec);
    H = []; return
end
H.n3min = sum(be - bs + 1) / fs / 60;
say('   N3: %.1f min in %d block(s) [%s]', H.n3min, numel(bs), H.n3source);

% (b) filters: notch at the mains harmonics, ripple band-pass, broadband (1-250 Hz) for display
nyq = fs / 2;
[z, p, k] = butter(3, [cfg.hfo.band(1) min(cfg.hfo.band(2), 0.95 * nyq)] / nyq, 'bandpass'); [sosB, gB] = zp2sos(z, p, k);
[z, p, k] = butter(2, [1 min(250, 0.95 * nyq)] / nyq, 'bandpass'); [sosW, gW] = zp2sos(z, p, k);
[z, p, k] = butter(2, [cfg.lock.bandpass(1) min(cfg.lock.bandpass(2), 0.95 * nyq)] / nyq, 'bandpass'); [sosL, gL] = zp2sos(z, p, k);   % ripple-locked ERP band
sosN = {}; gN = [];
if cfg.notchHz > 0
    for f0 = cfg.notchHz * (1:floor((nyq - 4) / cfg.notchHz))
        [z, p, k] = butter(2, [f0 - 1.5 f0 + 1.5] / nyq, 'stop'); [s1, g1] = zp2sos(z, p, k);
        sosN{end+1} = s1; gN(end+1) = g1; %#ok<AGROW>
    end
end

% (c) detection block by block
pad = round(fs);
half = round(cfg.hfo.snipHalfSec * fs);
mergeS = round(cfg.hfo.mergeMs / 1000 * fs);
EV = cell(numel(bs), 1); SN = cell(numel(bs), 1); EC = cell(numel(bs), 1);
rng(7, 'twister');
lkPre = round(cfg.lock.preSec * fs); lkPost = round(cfg.lock.postSec * fs); lkBase = 1:max(1, round(0.2 * fs));
lkSum = zeros(nCh, lkPre + lkPost + 1); lkN = 0;
for b = 1:numel(bs)
    a = max(1, bs(b) - pad); z2 = min(EEG.pnts, be(b) + pad);
    X = double(EEG.data(:, a:z2))';                                   % samples x channels
    if strcmpi(cfg.hfo.reref, 'average'), X = X - mean(X, 2); end
    X = X - mean(X, 1);
    for q = 1:numel(sosN), X = filtfilt(sosN{q}, gN(q), X); end
    BP = filtfilt(sosB, gB, X);                                       % 80-250 Hz, zero phase
    ENV = abs(hilbert(BP));                                           % envelope of the ripple band
    i1 = bs(b) - a + 1; i2 = be(b) - a + 1;
    thr = mean(ENV(i1:i2, :), 1) + cfg.hfo.thrSD * std(ENV(i1:i2, :), 0, 1);
    M = false(i2 - i1 + 1, nCh);
    ev = zeros(0, 8);
    for c = 1:nCh
        above = ENV(i1:i2, c) > thr(c);
        dd = diff([0; above; 0]);
        s0 = find(dd == 1); e0 = find(dd == -1) - 1;
        if isempty(s0), continue; end
        mg = (s0(2:end) - e0(1:end-1) - 1) < mergeS;                  % merge detections closer than cfg.hfo.mergeMs
        s1 = s0([true; ~mg]); e1 = e0([~mg; true]);
        dur = (e1 - s1 + 1) / fs * 1000;
        ok = dur >= cfg.hfo.minDurMs & dur <= cfg.hfo.maxDurMs;
        s1 = s1(ok); e1 = e1(ok); dur = dur(ok);
        if isempty(s1), continue; end
        y = BP(i1:i2, c);
        pk = [false; y(2:end-1) > y(1:end-2) & y(2:end-1) >= y(3:end) & y(2:end-1) > 0.5 * thr(c); false];   % oscillation peaks
        cs = [0; cumsum(pk)];
        npk = cs(e1 + 1) - cs(s1);
        for j = find(npk >= cfg.hfo.minPeaks)'
            seg = s1(j):e1(j);
            [amp, im] = max(abs(y(seg)));
            pi_ = seg(pk(seg));
            if numel(pi_) >= 2, fq = (numel(pi_) - 1) / ((pi_(end) - pi_(1)) / fs); else, fq = NaN; end
            ev(end+1, :) = [c, s1(j), e1(j), amp, dur(j), fq, seg(1) + im - 1, thr(c)]; %#ok<AGROW>
            M(s1(j):e1(j), c) = true;
        end
    end
    if ~isempty(ev) && nCh >= 5                                       % artefact: the same burst on (almost) all channels
        conc = mean(M, 2);
        art = false(size(ev, 1), 1);
        for r = 1:size(ev, 1), art(r) = max(conc(ev(r, 2):ev(r, 3))) >= cfg.hfo.maxChanFrac; end
        ev = ev(~art, :);
    end
    if cfg.lock.enable && ~isempty(ev) && lkN < cfg.lock.maxEvents           % ripple-locked average (all channels, 1-30 Hz)
        XL = filtfilt(sosL, gL, X);
        pl = ev(:, 7) + i1 - 1;
        okL = find(pl - lkPre >= 1 & pl + lkPost <= size(X, 1));
        if numel(okL) > cfg.lock.maxEvents - lkN, okL = okL(randperm(numel(okL), cfg.lock.maxEvents - lkN)); end
        for rL = okL(:)'
            sg = XL(pl(rL) - lkPre:pl(rL) + lkPost, :)';
            sg = sg - mean(sg(:, lkBase), 2);
            lkSum = lkSum + sg; lkN = lkN + 1;
        end
    end
    if ~isempty(ev)
        EV{b} = [ev(:, 1), (bs(b) + ev(:, 7) - 1) / fs, ev(:, 4:6)];   % channel, time (s), amp, dur, freq
        pidx = ev(:, 7) + i1 - 1;
        ok = find(pidx - half >= 1 & pidx + half <= size(X, 1));
        if numel(ok) > 60, ok = ok(randperm(numel(ok), 60)); end
        if ~isempty(ok)
            BB = filtfilt(sosW, gW, X);
            sn = repmat(struct('ch', 0, 'amp', 0, 'thr', 0, 'bb', [], 'bp', [], 'env', []), numel(ok), 1);
            for r = 1:numel(ok)
                rr = ok(r); w = pidx(rr) - half:pidx(rr) + half; c = ev(rr, 1);
                sn(r) = struct('ch', c, 'amp', ev(rr, 4), 'thr', ev(rr, 8), 'bb', single(BB(w, c)), 'bp', single(BP(w, c)), 'env', single(ENV(w, c)));
            end
            SN{b} = sn;
        end
    end
    n10 = floor((i2 - i1 + 1) / 10);                                  % envelope, 100 Hz, for envelope correlation
    E10 = reshape(mean(reshape(ENV(i1:i1 + n10 * 10 - 1, :), 10, n10, nCh), 1), n10, nCh);
    EC{b} = single(E10);
end
ev = vertcat(EV{:});
if isempty(ev), ev = zeros(0, 5); end
H.evCh = ev(:, 1); H.evT = ev(:, 2); H.evAmp = ev(:, 3); H.evDur = ev(:, 4); H.evFreq = ev(:, 5);
H.rate = accumarray([H.evCh; nCh], [ones(size(H.evCh)); 0], [nCh 1])' / H.n3min;      % events per minute and channel
sn = vertcat(SN{:});
if numel(sn) > cfg.hfo.maxSnip, sn = sn(randperm(numel(sn), cfg.hfo.maxSnip)); end
H.snip = sn;
say('   %d ripple event(s), mean %.2f events/min/channel', size(ev, 1), mean(H.rate));
if lkN > 0, H.lock = single(lkSum / lkN); H.lockT = (-lkPre:lkPost) / fs; H.nLock = lkN; end
ec = vertcat(EC{:});
if size(ec, 1) > 10, H.envcorr = corrcoef(double(ec)); end

% (d) N3 power spectrum (Welch) and coherence from 2-s windows lying completely inside N3
win = 2 * round(cfg.hfo.psdWinSec * fs / 2); hop = win / 2;      % even window length
starts = [];
for b = 1:numel(bs), starts = [starts, bs(b):hop:(be(b) - win + 1)]; end %#ok<AGROW>
stride = max(1, ceil(numel(starts) / cfg.hfo.maxWin));
starts = starts(1:stride:end);
if numel(starts) >= 10
    h = hann(win);
    f = (0:win / 2)' * fs / win;
    fk = f <= cfg.hfo.band(2);
    nB = numel(cfg.hfo.connBands);
    bi = cell(1, nB); Sxy = cell(1, nB);
    for bb = 1:nB
        bi{bb} = find(f >= cfg.hfo.connBands{bb}(1) & f <= cfg.hfo.connBands{bb}(2));
        Sxy{bb} = zeros(nCh, nCh, numel(bi{bb}));
    end
    Sxx = zeros(win / 2 + 1, nCh);
    for i = 1:numel(starts)
        Y = double(EEG.data(:, starts(i):starts(i) + win - 1))';
        if strcmpi(cfg.hfo.reref, 'average'), Y = Y - mean(Y, 2); end
        Y = (Y - mean(Y, 1)) .* h;
        F = fft(Y, win, 1);
        F = F(1:win / 2 + 1, :);
        Sxx = Sxx + abs(F) .^ 2;
        for bb = 1:nB
            for q = 1:numel(bi{bb})
                v = F(bi{bb}(q), :).';
                Sxy{bb}(:, :, q) = Sxy{bb}(:, :, q) + v * v';
            end
        end
    end
    H.f = f(fk);
    H.psd = (Sxx(fk, :) / numel(starts)) * 2 / (fs * sum(h .^ 2));   % uV^2/Hz
    H.coh = zeros(nCh, nCh, nB);
    for bb = 1:nB
        sx = Sxx(bi{bb}, :);
        c = zeros(nCh);
        for q = 1:numel(bi{bb}), c = c + abs(Sxy{bb}(:, :, q)) .^ 2 ./ (sx(q, :)' * sx(q, :)); end
        H.coh(:, :, bb) = c / numel(bi{bb});
    end
else
    say('   Fewer than 10 usable 2-s N3 windows: spectrum and coherence skipped for this file.');
end
end

%% ---------------------------- HFO HELPERS (statistics, regions, plotting) -----------------------
function msg = hfo_check(S, needGroups, minPer)
% Empty string = OK, otherwise the reason why a figure cannot be made.
msg = '';
if ~isfield(S, 'H') || isempty(S.H)
    msg = 'No HFO/N3 data (needs files sampled at >= 600 Hz and cfg.hfo.enable = true): skipped.'; return
end
if needGroups
    g = [S.H.group];
    if nnz(g == 1) < minPer || nnz(g == 2) < minPer
        msg = sprintf('Needs >= %d file(s) in each of the 2 groups (found %d and %d): set cfg.groupPatterns, e.g. {''focal'',''generalized''}.', ...
            minPer, nnz(g == 1), nnz(g == 2));
    end
end
end

function nm = hfo_names(cfg)
nm = cfg.groupNames;
if numel(nm) < 2, nm = cfg.groupPatterns; end
if numel(nm) < 2, nm = {'Group 1', 'Group 2'}; end
end

function c = group_colors()
c = [0.85 0.20 0.15; 0.00 0.45 0.74];
end

function r = region_of(labs)
% Scalp region of each 10-20 / 10-10 label ('' = not used, e.g. mastoids).
r = cell(size(labs));
for i = 1:numel(labs)
    l = upper(strtrim(labs{i}));
    if ~isempty(regexp(l, '^(FT|TP|T)\d*$', 'once')), r{i} = 'Temporal';
    elseif ~isempty(regexp(l, '^(PO|O|I)[0-9Z]*$', 'once')), r{i} = 'Occipital';
    elseif ~isempty(regexp(l, '^(CP|P)[0-9Z]*$', 'once')), r{i} = 'Parietal';
    elseif ~isempty(regexp(l, '^(FC|C)[0-9Z]*$', 'once')), r{i} = 'Central';
    elseif ~isempty(regexp(l, '^(FP|AF|F)[0-9Z]*$', 'once')), r{i} = 'Frontal';
    else, r{i} = '';
    end
end
end

function t = t_crit_df(df)
% Two-sided 95% critical t value for df degrees of freedom (base MATLAB).
if ~(df >= 1), t = NaN; return; end
x = betaincinv(0.05, df / 2, 0.5);
t = sqrt(df * (1 / x - 1));
end

function s = p_text(p)
if ~isfinite(p), s = 'p = n/a'; elseif p < 0.001, s = 'p < 0.001'; else, s = sprintf('p = %.3f', p); end
end

function q = bh_fdr(p)
% Benjamini-Hochberg false-discovery-rate adjusted p-values (NaN-safe).
q = nan(size(p)); ok = find(isfinite(p));
[ps, o] = sort(p(ok));
m = numel(ps);
qq = min(1, cummin(ps(:) .* m ./ (1:m)', 'reverse'));
q(ok(o)) = qq;
end

function st = two_group_stats(a, b, nPerm)
% Welch t-test, permutation test, mean difference with 95% CI and Hedges g with 95% CI (a minus b).
a = a(isfinite(a)); b = b(isfinite(b)); a = a(:); b = b(:);
n1 = numel(a); n2 = numel(b);
st = struct('n1', n1, 'n2', n2, 'm1', mean(a), 'm2', mean(b), 'diff', NaN, 'lo', NaN, 'hi', NaN, ...
    'p', NaN, 'pperm', NaN, 'g', NaN, 'glo', NaN, 'ghi', NaN);
if n1 < 2 || n2 < 2, return; end
va = var(a) / n1; vb = var(b) / n2;
df = (va + vb) ^ 2 / (va ^ 2 / (n1 - 1) + vb ^ 2 / (n2 - 1));
st.diff = st.m1 - st.m2;
if isfinite(df) && df > 0
    tc = t_crit_df(df);
    st.lo = st.diff - tc * sqrt(va + vb); st.hi = st.diff + tc * sqrt(va + vb);
    st.p = t_test_p(a, b, false);
end
sp = sqrt(((n1 - 1) * var(a) + (n2 - 1) * var(b)) / (n1 + n2 - 2));
if sp > 0
    J = 1 - 3 / (4 * (n1 + n2) - 9);
    st.g = J * st.diff / sp;
    se = sqrt((n1 + n2) / (n1 * n2) + st.g ^ 2 / (2 * (n1 + n2)));
    st.glo = st.g - 1.96 * se; st.ghi = st.g + 1.96 * se;
end
if nPerm > 0
    x = [a; b]; obs = abs(st.diff); cnt = 0;
    for i = 1:nPerm
        pr = x(randperm(numel(x)));
        if abs(mean(pr(1:n1)) - mean(pr(n1 + 1:end))) >= obs - 1e-12, cnt = cnt + 1; end
    end
    st.pperm = (cnt + 1) / (nPerm + 1);
end
end

function v = med_or_nan(x)
x = x(isfinite(x));
if numel(x) < 3, v = NaN; else, v = median(x); end
end

function bar_dots(ax, x, v, col)
% Bar = mean, whisker = 95% CI, dots = individual values.
v = v(isfinite(v));
if isempty(v), return; end
m = mean(v); n = numel(v);
bar(ax, x, m, 0.6, 'FaceColor', col, 'FaceAlpha', 0.5, 'EdgeColor', col);
if n > 1
    errorbar(ax, x, m, t_crit_df(n - 1) * std(v) / sqrt(n), 'k', 'LineWidth', 1.4, 'CapSize', 10);
end
scatter(ax, x + 0.14 * (rand(size(v)) - 0.5), v, 22, 'k', 'filled', 'MarkerFaceAlpha', 0.45);
end

function [labs, cl, M] = hfo_rate_matrix(S)
% Subjects x channels matrix of HFO rates (events/min), channels aligned by label to the first file.
labs = S.H(1).labels; cl = S.H(1).chanlocs;
M = nan(numel(S.H), numel(labs));
for s = 1:numel(S.H)
    [tf, loc] = ismember(lower(labs), lower(S.H(s).labels));
    M(s, tf) = S.H(s).rate(loc(tf));
end
end

function m = mean_offdiag(C)
if isempty(C), m = NaN; return; end
n = size(C, 1); C(1:n + 1:end) = NaN;
m = mean(C(:), 'omitnan');
end

function M = hfo_metrics(S, cfg)
% One value per file for every summary measure (used by the statistics and classification figures).
reg = {'Frontal', 'Temporal', 'Central', 'Parietal', 'Occipital'};
add = @(nm, v) struct('name', nm, 'v', v(:));
M = add('HFO rate (events/min/channel)', arrayfun(@(h) mean(h.rate, 'omitnan'), S.H));
M(end+1) = add('Median amplitude (\muV)', arrayfun(@(h) med_or_nan(h.evAmp), S.H));
M(end+1) = add('Median duration (ms)', arrayfun(@(h) med_or_nan(h.evDur), S.H));
M(end+1) = add('Median frequency (Hz)', arrayfun(@(h) med_or_nan(h.evFreq), S.H));
[labs, ~, R] = hfo_rate_matrix(S);
rg = region_of(labs);
for r = 1:numel(reg)
    M(end+1) = add(['Rate: ' reg{r}], mean(R(:, strcmp(rg, reg{r})), 2, 'omitnan')); %#ok<AGROW>
end
for b = 1:numel(cfg.hfo.bands)
    e = cfg.hfo.bands(b).edges;
    ab = arrayfun(@(h) band_of(h, e), S.H);
    if e(1) >= 80
        M(end+1) = add(['log10 power: ' cfg.hfo.bands(b).name], log10(ab)); %#ok<AGROW>
    else
        tot = arrayfun(@(h) band_of(h, [0.5 45]), S.H);
        M(end+1) = add(['Relative power: ' cfg.hfo.bands(b).name], 100 * ab ./ tot); %#ok<AGROW>
    end
end
for b = 1:numel(cfg.hfo.connBands)
    M(end+1) = add(sprintf('Coherence %g-%g Hz', cfg.hfo.connBands{b}), arrayfun(@(h) mean_offdiag_band(h, b), S.H)); %#ok<AGROW>
end
M(end+1) = add('Ripple-envelope correlation', arrayfun(@(h) mean_offdiag(h.envcorr), S.H));
end

function v = band_of(H, e)
% Power (uV^2) of the channel-averaged N3 spectrum in [e(1) e(2)] Hz.
if isempty(H.psd), v = NaN; return; end
m = H.f >= e(1) & H.f <= e(2);
v = trapz(H.f(m), mean(H.psd(m, :), 2, 'omitnan'));
end

function v = mean_offdiag_band(H, b)
if isempty(H.coh), v = NaN; else, v = mean_offdiag(H.coh(:, :, b)); end
end

function [subIdx, snIdx] = pool_snips(S, members)
subIdx = []; snIdx = [];
for s = members(:)'
    n = numel(S.H(s).snip);
    subIdx = [subIdx; repmat(s, n, 1)]; snIdx = [snIdx; (1:n)']; %#ok<AGROW>
end
end

function [labs, ord] = region_order(labs)
% Channels sorted by region (frontal ... occipital) and then label.
reg = region_of(labs);
names = {'Frontal', 'Temporal', 'Central', 'Parietal', 'Occipital', ''};
[~, ri] = ismember(reg, names);
ri(ri == 0) = numel(names);
[~, ord] = sortrows([ri(:), (1:numel(labs))']);
labs = labs(ord);
end

%% ------------------------------------ HFO FIGURE FUNCTIONS ---------------------------------------
function fig = fig_electrodes(S, cfg, ~)
% EEG electrode placement: labelled scalp map and the regions used later.
if ~isempty(S.ex), cl = S.ex.chanlocs; elseif isfield(S, 'H') && ~isempty(S.H), cl = S.H(1).chanlocs; else, cl = []; end
if isempty(cl) || ~has_locs(cl), disp('   No electrode positions: skipped.'); fig = []; return; end
cl = cl(~cellfun(@isempty, {cl.theta}));
labs = {cl.labels};
reg = region_of(labs);
names = {'Frontal', 'Temporal', 'Central', 'Parietal', 'Occipital'};
cols = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19; 0.49 0.18 0.56; 0.93 0.69 0.13];
fig = new_fig(cfg);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
try
    axes(ax); %#ok<LAXES>
    topoplot(zeros(1, numel(cl)), cl, 'style', 'blank', 'electrodes', 'labels', 'whitebk', 'on');
    title(ax, 'Electrode labels (top view, nose up)');
catch
    axis(ax, 'off'); title(ax, 'topoplot unavailable');
end
ax = nexttile(tl); hold(ax, 'on');
th = [cl.theta] * pi / 180; rd = [cl.radius];
x = rd .* sin(th); y = rd .* cos(th);
R = max(0.5, 1.08 * max(rd));
t = linspace(0, 2 * pi, 200);
plot(ax, R * sin(t), R * cos(t), 'k', 'LineWidth', 1.5);
plot(ax, [-0.08 0 0.08] * R / 0.5, [R, 1.12 * R, R], 'k', 'LineWidth', 1.5);                  % nose
plot(ax, R * [1 1.06 1.06 1], [0.1 0.1 -0.1 -0.1] * R / 0.5, 'k', 'LineWidth', 1.5);          % ears
plot(ax, -R * [1 1.06 1.06 1], [0.1 0.1 -0.1 -0.1] * R / 0.5, 'k', 'LineWidth', 1.5);
hl = gobjects(1, numel(names));
for r = 1:numel(names)
    m = strcmp(reg, names{r});
    hl(r) = scatter(ax, x(m), y(m), 160, cols(r, :), 'filled', 'MarkerEdgeColor', 'k');
end
m = cellfun(@isempty, reg);
if any(m), scatter(ax, x(m), y(m), 160, [0.7 0.7 0.7], 'filled', 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off'); end
for i = 1:numel(cl), text(ax, x(i), y(i), labs{i}, 'HorizontalAlignment', 'center', 'FontSize', 7, 'FontWeight', 'bold', 'Interpreter', 'none'); end
axis(ax, 'equal'); axis(ax, 'off'); xlim(ax, [-1.3 1.3] * R); ylim(ax, [-1.2 1.3] * R);
legend(ax, hl, names, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9);
title(ax, 'Regions used for the regional comparison');
title(tl, sprintf('EEG electrode placement (10-20 system, %d channels)', numel(cl)), 'FontWeight', 'bold');
end

function fig = fig_n3(S, cfg, ~)
% N3 identification: slow-wave activity per 30-s epoch (N3 epochs in green) and a 30-s N3 EEG example, per group.
msg = hfo_check(S, false, 0);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
sel = [];
for g = 1:2
    j = find([S.H.group] == g, 1);
    if ~isempty(j), sel(end+1) = j; end %#ok<AGROW>
end
if isempty(sel), sel = 1:min(2, numel(S.H)); end
nm = hfo_names(cfg);
fig = new_fig(cfg);
set(fig, 'Position', [100 100 cfg.figSize(1) 320 * numel(sel) + 60]);
tl = tiledlayout(numel(sel), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for r = 1:numel(sel)
    H = S.H(sel(r));
    if H.group >= 1 && H.group <= numel(nm), gl = nm{H.group}; else, gl = 'group not set'; end
    ax = nexttile(tl);
    n = numel(H.epochSw);
    th = ((0:n - 1) + 0.5) * cfg.n3.epochSec / 3600;
    b = bar(ax, th, 100 * H.epochSw, 1, 'FaceColor', 'flat', 'EdgeColor', 'none');
    cdat = repmat([0.70 0.70 0.70], n, 1);
    cdat(H.epochN3, :) = repmat([0.10 0.60 0.30], nnz(H.epochN3), 1);
    b.CData = cdat;
    yline(ax, 100 * cfg.n3.swFraction, 'k--', sprintf('%d%% rule', round(100 * cfg.n3.swFraction)), 'LabelHorizontalAlignment', 'left');
    xlim(ax, [0 max(th) + cfg.n3.epochSec / 3600]); ylim(ax, [0 100]); grid(ax, 'on');
    xlabel(ax, 'Time in recording (h)'); ylabel(ax, 'Slow-wave windows (%)');
    title(ax, sprintf('%s (%s): green = N3 epochs, %.1f min N3', gl, H.name, H.n3min), 'Interpreter', 'none', 'FontSize', 10);
    ax = nexttile(tl);
    plot(ax, H.segT, H.segY, 'Color', [0.1 0.1 0.1]); hold(ax, 'on');
    yline(ax, cfg.n3.swAmpUV / 2, 'r--'); yline(ax, -cfg.n3.swAmpUV / 2, 'r--');
    xlim(ax, [0 H.segT(end)]); grid(ax, 'on'); xlabel(ax, 'Time (s)'); ylabel(ax, sprintf('%s (\\muV)', H.segChan));
    title(ax, sprintf('30-s N3 EEG, %s, 0.5-35 Hz (dashed = +/-%g \\muV)', H.segChan, cfg.n3.swAmpUV / 2), 'Interpreter', 'none', 'FontSize', 10);
end
title(tl, sprintf('N3 sleep identification (%s)', S.H(sel(1)).n3source), 'Interpreter', 'none', 'FontWeight', 'bold');
end

function fig = fig_hfo_wave(S, cfg, ~)
% Detected ripple events: broadband trace, ripple-band trace with envelope and threshold, overlay of events.
msg = hfo_check(S, true, 1);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
nm = hfo_names(cfg); cg = group_colors();
fig = new_fig(cfg);
set(fig, 'Position', [100 100 cfg.figSize(1) 800]);
tl = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(3, 2);
for g = 1:2
    [si, ni] = pool_snips(S, find([S.H.group] == g));
    for r = 1:3, ax(r, g) = nexttile(tl, 2 * (r - 1) + g); end
    if isempty(si)
        title(ax(1, g), sprintf('%s: no ripple events detected', nm{g})); continue
    end
    amps = arrayfun(@(i) S.H(si(i)).snip(ni(i)).amp, 1:numel(si));
    [~, o] = sort(amps);
    j = o(max(1, ceil(0.75 * numel(o))));                  % a clear, typical event (75th percentile amplitude)
    sn = S.H(si(j)).snip(ni(j)); fs = S.H(si(j)).fs;
    t = (-(numel(sn.bb) - 1) / 2:(numel(sn.bb) - 1) / 2) / fs * 1000;
    plot(ax(1, g), t, sn.bb, 'Color', [0.1 0.1 0.1]);
    title(ax(1, g), sprintf('%s: %s, channel %s', nm{g}, S.H(si(j)).name, S.H(si(j)).labels{sn.ch}), 'Interpreter', 'none', 'FontSize', 10);
    ylabel(ax(1, g), 'Broadband 1-250 Hz (\muV)');
    hold(ax(2, g), 'on');
    plot(ax(2, g), t, sn.bp, 'Color', cg(g, :), 'LineWidth', 1);
    plot(ax(2, g), t, sn.env, 'k', 'LineWidth', 1.4);
    yline(ax(2, g), sn.thr, 'k--', 'threshold');
    ylabel(ax(2, g), sprintf('%g-%g Hz (\\muV)', cfg.hfo.band));
    hold(ax(3, g), 'on');
    k = find(si == si(j));
    if numel(k) > 25, k = k(randperm(numel(k), 25)); end
    A = zeros(numel(k), numel(sn.bp));
    for q = 1:numel(k)
        A(q, :) = S.H(si(k(q))).snip(ni(k(q))).bp;
        plot(ax(3, g), t, A(q, :), 'Color', [cg(g, :) 0.25]);
    end
    plot(ax(3, g), t, mean(abs(A), 1), 'k', 'LineWidth', 2);
    ylabel(ax(3, g), sprintf('Up to 25 events, this file (\\muV)\nblack = mean |amplitude|'));
    xlabel(ax(3, g), 'Time relative to ripple peak (ms)');
    for r = 1:3, grid(ax(r, g), 'on'); xlim(ax(r, g), t([1 end])); end
end
title(tl, sprintf('HFO (ripple, %g-%g Hz) detection: example events', cfg.hfo.band), 'FontWeight', 'bold');
end

function fig = fig_hfo_tf(S, cfg, ~)
% Time-frequency spectrograms around the ripple peak: one example event and the average of all stored events, per group.
msg = hfo_check(S, true, 1);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
nm = hfo_names(cfg);
fig = new_fig(cfg);
set(fig, 'Position', [100 100 cfg.figSize(1) 760]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
Ex = cell(1, 2); Av = cell(1, 2); tt = []; ff = [];
for g = 1:2
    [si, ni] = pool_snips(S, find([S.H.group] == g));
    if isempty(si), continue; end
    fs = S.H(si(1)).fs;
    w = round(0.05 * fs); ov = w - max(1, round(0.002 * fs));
    P = [];
    for i = 1:min(numel(si), 150)
        x = double(S.H(si(i)).snip(ni(i)).bb);
        [~, f, t, ps] = spectrogram(x, hamming(w), ov, 256, fs);
        if isempty(P), P = zeros(size(ps)); end
        P = P + ps;
        if i == 1, Ex{g} = ps; end
    end
    m = f >= 20 & f <= 300;
    ff = f(m); tt = (t - (numel(x) - 1) / 2 / fs) * 1000;
    amps = arrayfun(@(i) S.H(si(i)).snip(ni(i)).amp, 1:numel(si));
    [~, o] = sort(amps);
    j = o(max(1, ceil(0.75 * numel(o))));
    [~, ~, ~, ps] = spectrogram(double(S.H(si(j)).snip(ni(j)).bb), hamming(w), ov, 256, fs);
    Ex{g} = ps(m, :);
    P = P(m, :) / min(numel(si), 150);
    base = mean(P(:, tt < -100), 2);
    Av{g} = 10 * log10(P ./ base);
end
Lc = 1; for g = 1:2, if ~isempty(Av{g}), Lc = max(Lc, max(abs(Av{g}(:)))); end, end
for g = 1:2
    ax = nexttile(tl, g);
    if isempty(Ex{g}), title(ax, sprintf('%s: no events', nm{g})); continue; end
    imagesc(ax, tt, ff, 10 * log10(Ex{g})); axis(ax, 'xy'); colormap(ax, parula(256));
    cb = colorbar(ax); cb.Label.String = 'Power (dB re 1 \muV^2/Hz)';
    xline(ax, 0, 'w--'); ylabel(ax, 'Frequency (Hz)');
    yline(ax, cfg.hfo.band(1), 'w:'); yline(ax, cfg.hfo.band(2), 'w:');
    title(ax, sprintf('%s: example event', nm{g}), 'Interpreter', 'none');
    ax = nexttile(tl, 2 + g);
    imagesc(ax, tt, ff, Av{g}); axis(ax, 'xy'); colormap(ax, diverging_map(256)); set_clim(ax, [-Lc Lc]);
    cb = colorbar(ax); cb.Label.String = 'dB vs. pre-event (-200 to -100 ms)';
    xline(ax, 0, 'k--'); ylabel(ax, 'Frequency (Hz)'); xlabel(ax, 'Time relative to ripple peak (ms)');
    yline(ax, cfg.hfo.band(1), 'k:'); yline(ax, cfg.hfo.band(2), 'k:');
    title(ax, sprintf('%s: average of up to 150 events', nm{g}), 'Interpreter', 'none');
end
title(tl, 'HFO time-frequency spectrograms (dotted lines = ripple band)', 'FontWeight', 'bold');
end

function fig = fig_hfo_rate(S, cfg, ~)
% HFO rate (events per minute of N3 and channel): groups compared, with N3 duration as a control.
msg = hfo_check(S, true, 2);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
rng(3, 'twister');
nm = hfo_names(cfg); cg = group_colors();
r = arrayfun(@(h) mean(h.rate, 'omitnan'), S.H); g = [S.H.group];
a = r(g == 1); b = r(g == 2);
st = two_group_stats(a, b, cfg.hfo.nPerm);
fig = new_fig(cfg);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
bar_dots(ax, 1, a, cg(1, :)); bar_dots(ax, 2, b, cg(2, :));
set(ax, 'XTick', 1:2, 'XTickLabel', {sprintf('%s (n=%d)', nm{1}, st.n1), sprintf('%s (n=%d)', nm{2}, st.n2)}, 'TickLabelInterpreter', 'none');
ylabel(ax, 'HFO rate (events / min of N3 / channel)'); grid(ax, 'on');
title(ax, sprintf('Welch %s, permutation %s\nHedges g = %.2f [%.2f, %.2f]; difference = %.3f [%.3f, %.3f]', ...
    p_text(st.p), p_text(st.pperm), st.g, st.glo, st.ghi, st.diff, st.lo, st.hi), 'FontSize', 10);
ax = nexttile(tl); hold(ax, 'on');
n3 = [S.H.n3min];
scatter(ax, n3(g == 1), a, 50, cg(1, :), 'filled'); scatter(ax, n3(g == 2), b, 50, cg(2, :), 'filled');
legend(ax, nm(1:2), 'Interpreter', 'none', 'Location', 'best');
xlabel(ax, 'N3 duration analysed (min)'); ylabel(ax, 'HFO rate (events / min / channel)'); grid(ax, 'on');
title(ax, 'Control: rate versus amount of N3 analysed', 'FontSize', 10);
title(tl, 'HFO rate: focal versus generalized epilepsy (N3 sleep)', 'FontWeight', 'bold');
end

function fig = fig_hfo_dist(S, cfg, ~)
% Distribution of ripple amplitude, duration and frequency (all events, per group) with subject-level tests.
msg = hfo_check(S, true, 1);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
rng(4, 'twister');
nm = hfo_names(cfg); cg = group_colors();
fld = {'evAmp', 'evDur', 'evFreq'};
xl = {'Amplitude (\muV)', 'Duration (ms)', 'Mean frequency (Hz)'};
fig = new_fig(cfg);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    V = cell(1, 2); med = nan(numel(S.H), 1);
    for g = 1:2
        m = find([S.H.group] == g);
        V{g} = cell2mat(arrayfun(@(i) S.H(i).(fld{k})(:), m(:), 'UniformOutput', false));
        V{g} = V{g}(isfinite(V{g}));
        med(m) = arrayfun(@(i) med_or_nan(S.H(i).(fld{k})), m);
    end
    allv = [V{1}; V{2}];
    if isempty(allv), title(ax, 'no events'); continue; end
    edges = linspace(min(allv), max(allv), 31);
    if edges(1) == edges(end), edges = edges(1) + (-1:1) * 0.5; end
    hh = gobjects(1, 2);
    for g = 1:2
        if isempty(V{g}), continue; end
        hh(g) = histogram(ax, V{g}, edges, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', cg(g, :), 'LineWidth', 2);
        xline(ax, median(V{g}), '--', 'Color', cg(g, :), 'LineWidth', 1.2);
    end
    st = two_group_stats(med([S.H.group] == 1), med([S.H.group] == 2), cfg.hfo.nPerm);
    xlabel(ax, xl{k}); ylabel(ax, 'Proportion of events'); grid(ax, 'on');
    ok = isgraphics(hh);
    legend(ax, hh(ok), arrayfun(@(g) sprintf('%s (%d events, median %.3g)', nm{g}, numel(V{g}), median(V{g})), find(ok), 'UniformOutput', false), ...
        'Interpreter', 'none', 'Location', 'northeast', 'FontSize', 8);
    title(ax, sprintf('File medians: %s (g = %.2f)', p_text(st.p), st.g), 'FontSize', 10);
end
title(tl, 'HFO amplitude, duration and frequency distributions (dashed = group median)', 'FontWeight', 'bold');
end

function fig = fig_hfo_topo(S, cfg, ~)
% Scalp maps of the mean HFO rate, one per group, same colour scale.
msg = hfo_check(S, true, 1);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
[labs, cl, R] = hfo_rate_matrix(S);
if ~has_locs(cl), disp('   No electrode positions: skipped.'); fig = []; return; end
nm = hfo_names(cfg); g = [S.H.group];
V = zeros(numel(labs), 2);
for k = 1:2
    V(:, k) = mean(R(g == k, :), 1, 'omitnan')';
    V(isnan(V(:, k)), k) = mean(V(:, k), 'omitnan');
end
L = max(V(:)); if ~(L > 0), L = 1; end
fig = new_fig(cfg);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:2
    ax = nexttile(tl);
    topo(ax, V(:, k), cl, [0 L], parula(256));
    title(ax, sprintf('%s (n=%d)', nm{k}, nnz(g == k)), 'Interpreter', 'none');
end
cb = colorbar(ax, 'eastoutside'); cb.Layout.Tile = 'east'; cb.Label.String = 'HFO rate (events / min of N3)';
title(tl, 'Scalp distribution of ripple HFO rate in N3, per group', 'FontWeight', 'bold');
end

function fig = fig_hfo_diff(S, cfg, ~)
% Combined map: group 1 minus group 2 (events/min) and the channel-wise Welch t, marking p < 0.05 (uncorrected).
msg = hfo_check(S, true, 2);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
[labs, cl, R] = hfo_rate_matrix(S);
if ~has_locs(cl), disp('   No electrode positions: skipped.'); fig = []; return; end
nm = hfo_names(cfg); g = [S.H.group];
nL = numel(labs); D = nan(nL, 1); T = nan(nL, 1); P = nan(nL, 1);
for c = 1:nL
    a = R(g == 1, c); b = R(g == 2, c);
    st = two_group_stats(a, b, 0);
    D(c) = st.diff;
    if isfinite(st.p)
        P(c) = st.p;
        va = var(a(isfinite(a))) / nnz(isfinite(a)); vb = var(b(isfinite(b))) / nnz(isfinite(b));
        T(c) = st.diff / sqrt(va + vb);
    end
end
D(isnan(D)) = 0; T(isnan(T)) = 0;
sig = find(P < 0.05);
q = bh_fdr(P); sigq = find(q < 0.05);
fig = new_fig(cfg);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
cm = diverging_map(256);
ax = nexttile(tl);
L = max(abs(D)); if ~(L > 0), L = 1; end
topo(ax, D, cl, [-L L], cm, sig);
cb = colorbar(ax); cb.Label.String = sprintf('Rate difference (events/min): + = more in %s', nm{1});
title(ax, sprintf('%s minus %s', nm{1}, nm{2}), 'Interpreter', 'none');
ax = nexttile(tl);
L = max(abs(T)); if ~(L > 0), L = 1; end
topo(ax, T, cl, [-L L], cm, sig);
cb = colorbar(ax); cb.Label.String = 'Welch t';
title(ax, 'Channel-wise t value');
title(tl, sprintf('Where is HFO activity concentrated? (o = p < 0.05 uncorrected: %d channel(s); FDR q < 0.05: %d channel(s))', numel(sig), numel(sigq)), 'FontWeight', 'bold');
end

function fig = fig_hfo_region(S, cfg, ~)
% HFO rate in frontal, temporal, central, parietal and occipital regions, per group (FDR-corrected tests).
msg = hfo_check(S, true, 2);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
rng(5, 'twister');
nm = hfo_names(cfg); cg = group_colors();
[labs, ~, R] = hfo_rate_matrix(S);
reg = {'Frontal', 'Temporal', 'Central', 'Parietal', 'Occipital'};
rg = region_of(labs); g = [S.H.group];
P = nan(1, 5); St = cell(1, 5); Y = cell(5, 2);
for r = 1:5
    v = mean(R(:, strcmp(rg, reg{r})), 2, 'omitnan');
    Y{r, 1} = v(g == 1); Y{r, 2} = v(g == 2);
    St{r} = two_group_stats(Y{r, 1}, Y{r, 2}, 0);
    P(r) = St{r}.p;
end
Q = bh_fdr(P);
fig = new_fig(cfg); ax = gca; hold(ax, 'on');
w = 0.18; top = 0;
for r = 1:5
    for k = 1:2
        bar_dots(ax, r + (k - 1.5) * 2 * w, Y{r, k}, cg(k, :));
        top = max([top; Y{r, k}(isfinite(Y{r, k}))]);
    end
end
for r = 1:5
    s = ''; if Q(r) < 0.05, s = ' *'; end
    text(ax, r, 1.08 * top, sprintf('%s\nq = %.3f%s', p_text(P(r)), Q(r), s), 'HorizontalAlignment', 'center', 'FontSize', 9);
end
ylim(ax, [0 1.3 * top + eps]);
set(ax, 'XTick', 1:5, 'XTickLabel', reg); grid(ax, 'on');
ylabel(ax, 'HFO rate (events / min of N3 / channel)');
hl = [plot(ax, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', cg(1, :), 'Color', cg(1, :)), plot(ax, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', cg(2, :), 'Color', cg(2, :))];
legend(ax, hl, nm(1:2), 'Interpreter', 'none', 'Location', 'northeast');
title(ax, 'Regional HFO rate (bars = mean, whiskers = 95% CI, dots = files; p = Welch, q = Benjamini-Hochberg over 5 regions)', 'FontSize', 10);
end

function fig = fig_hfo_psd(S, cfg, ~)
% N3 power spectrum per group and band power (absolute and relative) with p-values.
msg = hfo_check(S, true, 1);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
if all(arrayfun(@(h) isempty(h.psd), S.H)), disp('   No N3 spectra were computed: skipped.'); fig = []; return; end
rng(6, 'twister');
nm = hfo_names(cfg); cg = group_colors(); g = [S.H.group];
fig = new_fig(cfg);
set(fig, 'Position', [100 100 1400 520]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
f0 = S.H(find(~arrayfun(@(h) isempty(h.psd), S.H), 1)).f;
hh = gobjects(1, 2);
for k = 1:2
    mem = find(g == k & ~arrayfun(@(h) isempty(h.psd), S.H));
    if isempty(mem), continue; end
    A = nan(numel(f0), numel(mem));
    for i = 1:numel(mem), A(:, i) = interp1(S.H(mem(i)).f, mean(S.H(mem(i)).psd, 2, 'omitnan'), f0, 'linear', NaN); end
    mu = mean(A, 2, 'omitnan');
    if numel(mem) > 1
        se = std(A, 0, 2, 'omitnan') / sqrt(numel(mem));
        fill(ax, [f0; flipud(f0)], 10 * log10([max(mu - se, eps); flipud(mu + se)]), cg(k, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    hh(k) = plot(ax, f0, 10 * log10(mu), 'Color', cg(k, :), 'LineWidth', 2);
end
set(ax, 'XScale', 'log'); xlim(ax, [0.5 f0(end)]); grid(ax, 'on');
xregion_safe(ax, cfg.hfo.band);
xlabel(ax, 'Frequency (Hz, log axis)'); ylabel(ax, pwr_label());
ok = isgraphics(hh); n2 = nm(1:2); legend(ax, hh(ok), n2(ok), 'Interpreter', 'none', 'Location', 'southwest');
title(ax, 'N3 power spectrum (mean over channels, shaded = SEM; grey = ripple band)', 'FontSize', 10);
M = hfo_metrics(S, cfg);
names = {M.name};
sel = find(startsWith(names, 'log10 power')); selR = find(startsWith(names, 'Relative power'));
for p = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    if p == 1, idx = sel; yl = 'log10 ripple-band power (\muV^2)'; else, idx = selR; yl = 'Relative power (% of 0.5-45 Hz)'; end
    top = 0; pv = nan(1, numel(idx));
    for i = 1:numel(idx)
        a = M(idx(i)).v(g == 1); b = M(idx(i)).v(g == 2);
        bar_dots(ax, i - 0.18, a, cg(1, :)); bar_dots(ax, i + 0.18, b, cg(2, :));
        st = two_group_stats(a, b, 0); pv(i) = st.p;
        top = max([top; a(isfinite(a)); b(isfinite(b))]);
    end
    for i = 1:numel(idx), text(ax, i, top * 1.05 + eps, p_text(pv(i)), 'HorizontalAlignment', 'center', 'FontSize', 8); end
    set(ax, 'XTick', 1:numel(idx), 'XTickLabel', strrep(strrep(names(idx), 'Relative power: ', ''), 'log10 power: ', ''), 'TickLabelInterpreter', 'none');
    if numel(idx) > 3, xtickangle(ax, 30); end
    ylabel(ax, yl); grid(ax, 'on');
    if p == 1, title(ax, 'Ripple-band power (bars = mean, whiskers = 95% CI)', 'FontSize', 10); else, title(ax, 'Relative band power (Welch p per band)', 'FontSize', 10); end
end
title(tl, 'N3 power spectral density and frequency-band comparison between groups', 'FontWeight', 'bold');
end

function xregion_safe(ax, band)
% Grey patch over the ripple band (works in every MATLAB release).
yl = ylim(ax);
patch(ax, band([1 2 2 1]), yl([1 1 2 2]), [0.5 0.5 0.5], 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
ylim(ax, yl);
end

function fig = fig_hfo_conn(S, cfg, ~)
% Functional connectivity during N3 (coherence in two bands and ripple-envelope correlation): group means and difference.
msg = hfo_check(S, true, 1);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
nm = hfo_names(cfg); g = [S.H.group];
ref = lower(S.H(1).labels);
same = arrayfun(@(h) isequal(lower(h.labels), ref), S.H);
[labs, ord] = region_order(S.H(1).labels);
nB = numel(cfg.hfo.connBands); nM = nB + 1; n = numel(ref);
Mn = cell(nM, 2);
for m = 1:nM
    for k = 1:2
        A = [];
        for i = find(g == k & same)
            if m <= nB, C = S.H(i).coh; if ~isempty(C), C = C(:, :, m); end, else, C = S.H(i).envcorr; end
            if isequal(size(C), [n n]), A = cat(3, A, C(ord, ord)); end
        end
        if ~isempty(A), Mn{m, k} = mean(A, 3, 'omitnan'); end
    end
end
if all(cellfun(@isempty, Mn(:))), disp('   No connectivity matrices (too little N3 data): skipped.'); fig = []; return; end
mname = [arrayfun(@(b) sprintf('Coherence %g-%g Hz', cfg.hfo.connBands{b}), 1:nB, 'UniformOutput', false), {'Ripple-envelope correlation'}];
fig = new_fig(cfg);
set(fig, 'Position', [100 100 1250 300 * nM + 80]);
tl = tiledlayout(nM, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
step = max(1, ceil(n / 40));
for m = 1:nM
    hi = max([cellfun(@(x) max(x(:)), Mn(m, ~cellfun(@isempty, Mn(m, :)))), eps]);
    for k = 1:3
        ax = nexttile(tl);
        if k <= 2
            C = Mn{m, k};
            if isempty(C), axis(ax, 'off'); title(ax, sprintf('%s: no data', nm{k})); continue; end
            imagesc(ax, C); colormap(ax, parula(256)); set_clim(ax, [0 hi]);
            t = sprintf('%s - %s (mean %.2f)', mname{m}, nm{k}, mean_offdiag(C));
            cb = colorbar(ax); cb.Label.String = 'Coherence / r';
        else
            if isempty(Mn{m, 1}) || isempty(Mn{m, 2}), axis(ax, 'off'); continue; end
            C = Mn{m, 1} - Mn{m, 2}; L = max(abs(C(:))); if ~(L > 0), L = 1; end
            imagesc(ax, C); colormap(ax, diverging_map(256)); set_clim(ax, [-L L]);
            t = sprintf('Difference (%s - %s)', nm{1}, nm{2});
            cb = colorbar(ax); cb.Label.String = 'Difference';
        end
        axis(ax, 'image');
        set(ax, 'XTick', 1:step:n, 'XTickLabel', labs(1:step:n), 'YTick', 1:step:n, 'YTickLabel', labs(1:step:n), ...
            'TickLabelInterpreter', 'none', 'FontSize', 7);
        xtickangle(ax, 90);
        title(ax, t, 'Interpreter', 'none', 'FontSize', 9);
    end
end
title(tl, 'EEG functional connectivity in N3 (channels ordered frontal to occipital)', 'FontWeight', 'bold');
end

function fig = fig_hfo_stats(S, cfg, ~)
% Effect sizes (Hedges g, 95% CI) and p-values (Welch, FDR-corrected) for all summary measures.
msg = hfo_check(S, true, 2);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
rng(8, 'twister');
nm = hfo_names(cfg); g = [S.H.group];
M = hfo_metrics(S, cfg);
n = numel(M);
G = nan(n, 3); P = nan(n, 1); PP = nan(n, 1); D = nan(n, 3);
for i = 1:n
    st = two_group_stats(M(i).v(g == 1), M(i).v(g == 2), cfg.hfo.nPerm);
    G(i, :) = [st.g, st.glo, st.ghi]; P(i) = st.p; PP(i) = st.pperm; D(i, :) = [st.diff st.lo st.hi];
end
Q = bh_fdr(P);
y = n:-1:1;
fig = new_fig(cfg);
set(fig, 'Position', [100 100 1350 max(650, 34 * n + 120)]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
for i = 1:n
    if isfinite(G(i, 1))
        if Q(i) < 0.05, c = [0.85 0.2 0.15]; elseif P(i) < 0.05, c = [0.93 0.55 0.1]; else, c = [0.3 0.3 0.3]; end
        plot(ax, G(i, 2:3), [y(i) y(i)], '-', 'Color', c, 'LineWidth', 2);
        plot(ax, G(i, 1), y(i), 'o', 'MarkerFaceColor', c, 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
    end
end
xline(ax, 0, 'k--');
set(ax, 'YTick', 1:n, 'YTickLabel', fliplr({M.name}), 'TickLabelInterpreter', 'none'); ylim(ax, [0.5 n + 0.5]);
xlabel(ax, sprintf('Hedges g (95%% CI): positive = higher in %s', nm{1})); grid(ax, 'on');
title(ax, 'Effect sizes (red: FDR q < 0.05; orange: p < 0.05 only)', 'Interpreter', 'none', 'FontSize', 10);
ax = nexttile(tl); hold(ax, 'on');
lp = -log10(max(P, 1e-6));
barh(ax, y(isfinite(P)), lp(isfinite(P)), 0.6, 'FaceColor', [0.45 0.6 0.8]);
xline(ax, -log10(0.05), 'r--', 'p = 0.05');
for i = 1:n
    if isfinite(P(i))
        text(ax, lp(i) + 0.05, y(i), sprintf('%s,  q = %.3f,  perm. %s,  \\Delta = %.3g [%.3g, %.3g]', p_text(P(i)), Q(i), strrep(p_text(PP(i)), 'p ', 'p'), D(i, 1), D(i, 2), D(i, 3)), ...
            'FontSize', 8, 'VerticalAlignment', 'middle');
    end
end
set(ax, 'YTick', []); ylim(ax, [0.5 n + 0.5]); xlim(ax, [0 max(3.5, 1.9 * max([lp; 1]))]); grid(ax, 'on');
xlabel(ax, '-log_{10}(p), Welch t-test'); title(ax, 'p-values, FDR q, permutation p and mean difference [95% CI]', 'FontSize', 10);
title(tl, sprintf('Statistical comparison: %s (n = %d) vs %s (n = %d)', nm{1}, nnz(g == 1), nm{2}, nnz(g == 2)), 'Interpreter', 'none', 'FontWeight', 'bold');
end

function sc = cv_scores(X, y, k, nRep)
% Cross-validated LDA scores averaged over nRep random fold splits (stabilises tiny samples).
sc = zeros(size(y));
for r = 1:nRep
    rng(100 + r, 'twister');
    [~, s] = lda_crossval(X, y, k);
    sc = sc + s / nRep;
end
end

function fig = fig_hfo_class(S, cfg, ~)
% Classify focal versus generalized from the per-channel HFO rates: confusion matrix, ROC curve, permutation test.
msg = hfo_check(S, true, 4);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
nm = hfo_names(cfg); cg = group_colors();
[~, ~, R] = hfo_rate_matrix(S);
g = [S.H.group]; sel = find(g == 1 | g == 2);
X = log1p(R(sel, :)); y = g(sel)';
mu = mean(X, 1, 'omitnan');
for c = 1:size(X, 2), X(isnan(X(:, c)), c) = mu(c); end
X = X(:, all(isfinite(X), 1));
sd = std(X, 0, 1); sd(sd == 0) = 1;
X = (X - mean(X, 1)) ./ sd;
k = min(cfg.hfo.kfold, min(nnz(y == 1), nnz(y == 2)));
sc = cv_scores(X, y, k, cfg.hfo.nRepeat);
pred = 1 + (sc > 0);
C = accumarray([y, pred], 1, [2 2]);
[fpr, tpr, auc] = roc_curve(y, sc);
acc = mean(pred == y);
nP = cfg.hfo.nPerm; Yp = zeros(numel(y), nP);
rng(9, 'twister');
for i = 1:nP, Yp(:, i) = y(randperm(numel(y))); end
aucp = zeros(nP, 1);
for i = 1:nP
    [~, ~, aucp(i)] = roc_curve(Yp(:, i), cv_scores(X, Yp(:, i), k, 3));
end
pp = (sum(aucp >= auc) + 1) / (nP + 1);
fig = new_fig(cfg);
set(fig, 'Position', [100 100 1350 520]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
Cn = 100 * C ./ max(sum(C, 2), 1);
imagesc(ax, Cn); colormap(ax, parula(256)); set_clim(ax, [0 100]); axis(ax, 'image');
for i = 1:2
    for j = 1:2
        text(ax, j, i, sprintf('%d\n(%.1f%%)', C(i, j), Cn(i, j)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', 'w', 'FontSize', cfg.fontSize + 2);
    end
end
set(ax, 'XTick', 1:2, 'XTickLabel', nm(1:2), 'YTick', 1:2, 'YTickLabel', nm(1:2), 'TickLabelInterpreter', 'none');
xlabel(ax, 'Predicted'); ylabel(ax, 'True');
cb = colorbar(ax); cb.Label.String = 'Row-normalised (%)';
title(ax, sprintf('Confusion matrix (accuracy %.1f%%)', 100 * acc));
ax = nexttile(tl); hold(ax, 'on');
plot(ax, fpr, tpr, 'Color', [0.85 0.2 0.15], 'LineWidth', 2); plot(ax, [0 1], [0 1], 'k--');
axis(ax, 'square'); xlim(ax, [0 1]); ylim(ax, [0 1]); grid(ax, 'on');
xlabel(ax, 'False positive rate'); ylabel(ax, 'True positive rate');
legend(ax, {sprintf('LDA (AUC = %.2f)', auc), 'Chance'}, 'Location', 'southeast');
title(ax, sprintf('ROC curve (permutation %s)', p_text(pp)));
ax = nexttile(tl); hold(ax, 'on');
for k2 = 1:2
    scatter(ax, k2 + 0.15 * (rand(nnz(y == k2), 1) - 0.5), sc(y == k2), 45, cg(k2, :), 'filled');
end
yline(ax, 0, 'k--');
set(ax, 'XTick', 1:2, 'XTickLabel', nm(1:2), 'TickLabelInterpreter', 'none'); xlim(ax, [0.4 2.6]); grid(ax, 'on');
ylabel(ax, sprintf('Cross-validated score (> 0 = %s)', nm{2}));
title(ax, 'Score per file');
title(tl, sprintf('Focal vs generalized from channel-wise HFO rates: %d files, %d features, %d-fold CV x %d repeats', numel(y), size(X, 2), k, cfg.hfo.nRepeat), ...
    'Interpreter', 'none', 'FontWeight', 'bold');
end

%% ================= ADDITIONAL FIGURES 29-34: filtering, group maps, event-locked ERP, DIPFIT, biomarkers, pipeline =================
function fig = fig_filtering(S, cfg, ~)
% Filter settings, filter frequency responses, spectrum before/after and the filtered EEG itself.
if isempty(S.ex) || isempty(S.ex.raw) || isempty(S.ex.filt)
    disp('   Needs the generic pipeline (cfg.runGeneric = true): skipped.'); fig = []; return
end
raw = S.ex.raw; flt = S.ex.filt; fs = raw.srate;
lo = cfg.bandpass(1); hi = []; if numel(cfg.bandpass) > 1, hi = cfg.bandpass(2); end
fig = new_fig(cfg); set(fig, 'Position', [100 100 1350 900]);
tl = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% (1) settings
ax = nexttile(tl); axis(ax, 'off');
L = {'FILTER SETTINGS', ...
    sprintf('Generic pipeline (Figures 1-15):'), ...
    sprintf('  resample to %d Hz;  high-pass %s Hz (removes slow drift and DC offset)', cfg.resampleTo, num2str(lo)), ...
    sprintf('  low-pass %s Hz;  notch %g Hz (mains);  zero-phase FIR (EEGLAB pop_eegfiltnew)', num2str(hi), cfg.notchHz), ...
    sprintf('  re-reference: %s;  ICA (extended infomax) + ICLabel, Muscle/Eye > %.1f removed', strjoin(cellstr(cfg.reref), ','), cfg.ica.muscleThr), ...
    sprintf('Ripple / HFO pipeline (Figures 16-28):'), ...
    sprintf('  notch at the mains harmonics (%g, %g, ... Hz), Butterworth order 2, zero-phase', cfg.notchHz, 2 * cfg.notchHz), ...
    sprintf('  ripple band-pass %g-%g Hz, Butterworth order 3, zero-phase (filtfilt)', cfg.hfo.band(1), cfg.hfo.band(2)), ...
    sprintf('  detection: Hilbert envelope > mean + %g SD, %g-%g ms, >= %d peaks', cfg.hfo.thrSD, cfg.hfo.minDurMs, cfg.hfo.maxDurMs, cfg.hfo.minPeaks), ...
    sprintf('Event-locked ERP (Figure 31): band-pass %g-%g Hz', cfg.lock.bandpass(1), cfg.lock.bandpass(2)), ...
    sprintf('Source localisation (Figure 32): band-pass %g-%g Hz, %d Hz', cfg.dipfit.bandpass(1), cfg.dipfit.bandpass(2), cfg.dipfit.fs)};
text(ax, 0, 1, strjoin(L, newline), 'VerticalAlignment', 'top', 'FontSize', 9, 'Interpreter', 'none');
title(ax, 'Filter settings');
% (2) FIR response of the generic band-pass
ax = nexttile(tl); hold(ax, 'on');
done = false;
try
    [~, ~, b] = pop_eegfiltnew(raw, lo, hi, [], 0, 0, 0);
    [h, w] = freqz(b, 1, 8192, fs);
    plot(ax, w, 20 * log10(max(abs(h), 1e-6)), 'b', 'LineWidth', 1.6); done = true;
    ttl = sprintf('Generic band-pass (FIR, %d taps)', numel(b));
catch
end
if ~done
    nyq = fs / 2; edges = [lo, min([hi, 0.95 * nyq])] / nyq;
    [b, a] = butter(2, edges, 'bandpass'); [h, w] = freqz(b, a, 8192, fs);
    plot(ax, w, 40 * log10(max(abs(h), 1e-6)), 'b', 'LineWidth', 1.6); ttl = 'Generic band-pass (Butterworth equivalent)';
end
xline(ax, lo, 'r--'); if ~isempty(hi), xline(ax, hi, 'r--'); end
xlim(ax, [0 min(60, fs / 2)]); ylim(ax, [-80 5]); grid(ax, 'on');
xlabel(ax, 'Frequency (Hz)'); ylabel(ax, 'Gain (dB)'); title(ax, ttl);
% (3) HFO filters
ax = nexttile(tl); hold(ax, 'on');
fsH = cfg.hfo.maxFs; nyq = fsH / 2;
[b1, a1] = butter(3, [cfg.hfo.band(1) min(cfg.hfo.band(2), 0.95 * nyq)] / nyq, 'bandpass');
[h1, w1] = freqz(b1, a1, 8192, fsH);
plot(ax, w1, 2 * 20 * log10(max(abs(h1), 1e-6)), 'Color', [0.85 0.2 0.15], 'LineWidth', 1.6);
[b2, a2] = butter(2, [cfg.notchHz - 1.5, cfg.notchHz + 1.5] / nyq, 'stop');
[h2, w2] = freqz(b2, a2, 8192, fsH);
plot(ax, w2, 2 * 20 * log10(max(abs(h2), 1e-6)), 'Color', [0.2 0.6 0.2], 'LineWidth', 1.6);
xlim(ax, [0 300]); ylim(ax, [-80 5]); grid(ax, 'on');
legend(ax, {sprintf('Ripple band-pass %g-%g Hz', cfg.hfo.band(1), cfg.hfo.band(2)), sprintf('%g Hz mains notch', cfg.notchHz)}, 'Location', 'southeast', 'FontSize', 8);
xlabel(ax, 'Frequency (Hz)'); ylabel(ax, 'Gain (dB, zero-phase = squared)'); title(ax, sprintf('HFO filters (%d Hz sampling)', fsH));
% (4) spectrum before/after
ax = nexttile(tl); hold(ax, 'on');
n = min(raw.pnts, flt.pnts); n = min(n, round(60 * fs));
[p1, f1] = pwelch(double(raw.data(:, 1:n))', 2 * fs, fs, 2 * fs, fs);
[p2, f2] = pwelch(double(flt.data(:, 1:n))', 2 * fs, fs, 2 * fs, fs);
plot(ax, f1, 10 * log10(mean(p1, 2)), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.6);
plot(ax, f2, 10 * log10(mean(p2, 2)), 'b', 'LineWidth', 1.6);
xlim(ax, [0 min(60, fs / 2)]); grid(ax, 'on'); legend(ax, {'Raw', 'Filtered'}, 'FontSize', 8);
xlabel(ax, 'Frequency (Hz)'); ylabel(ax, pwr_label()); title(ax, 'Channel-average spectrum before / after filtering');
% (5) traces
ax = nexttile(tl, [1 2]); hold(ax, 'on');
i1 = max(1, round(cfg.rawWindowSec(1) * fs) + 1); i2 = min(n, round(cfg.rawWindowSec(2) * fs));
if i2 <= i1, i1 = 1; i2 = min(n, round(10 * fs)); end
t = (i1:i2) / fs; nC = min(flt.nbchan, 19);
Y = double(flt.data(1:nC, i1:i2)); Z = double(raw.data(1:nC, i1:i2)); Z = Z - mean(Z, 2);
off = 3 * median(std(Y, 0, 2)); if ~(off > 0), off = 1; end
for c = 1:nC
    plot(ax, t, Z(c, :) / 1 - (c - 1) * off, 'Color', [0.8 0.8 0.8], 'LineWidth', 0.6);
    plot(ax, t, Y(c, :) - (c - 1) * off, 'b', 'LineWidth', 0.8);
end
set(ax, 'YTick', -(nC - 1:-1:0) * off, 'YTickLabel', fliplr({flt.chanlocs(1:nC).labels}), 'TickLabelInterpreter', 'none');
ylim(ax, [-nC * off, off]); xlim(ax, [t(1) t(end)]); xlabel(ax, 'Time (s)');
title(ax, 'Scrolling EEG: raw (grey, mean removed) and filtered (blue), all channels');
title(tl, 'Filtering: settings, frequency responses and effect on the EEG', 'FontWeight', 'bold');
end

function [labs, cl, M, idx] = band_db_matrix(S, e)
% Subjects x channels matrix of N3 band power (dB re 1 uV^2/Hz) in band e = [lo hi] Hz, channels aligned by label.
idx = find(arrayfun(@(h) ~isempty(h.psd), S.H));
labs = S.H(idx(1)).labels; cl = S.H(idx(1)).chanlocs;
M = nan(numel(S.H), numel(labs));
for s = idx(:)'
    [tf, loc] = ismember(lower(labs), lower(S.H(s).labels));
    m = S.H(s).f >= e(1) & S.H(s).f <= e(2);
    pw = mean(S.H(s).psd(m, :), 1);
    pa = nan(1, numel(labs)); pa(tf) = pw(loc(tf));
    M(s, :) = 10 * log10(pa);
end
end

function topo_marks(ax, cl, sig)
% Head outline with electrodes; red squares = channels in sig.
ii = find(~cellfun(@isempty, {cl.theta}));
axes(ax); %#ok<LAXES>
args = {'electrodes', 'on', 'style', 'blank', 'whitebk', 'on'};
[tf, pos] = ismember(sig, ii);
if any(tf), args = [args, {'emarker2', {pos(tf), 's', 'r', 9, 2}}]; end
topoplot(zeros(numel(ii), 1), cl(ii), args{:});
end

function [V1, V2, P, nSig, nSigQ] = group_maps(M, g)
% Group means (channels x 1) and channel-wise Welch p between group 1 and 2 for a subjects x channels matrix.
nC = size(M, 2); V1 = nan(nC, 1); V2 = V1; P = V1;
for c = 1:nC
    a = M(g == 1, c); b = M(g == 2, c);
    V1(c) = mean(a, 'omitnan'); V2(c) = mean(b, 'omitnan');
    st = two_group_stats(a, b, 0); P(c) = st.p;
end
V1(isnan(V1)) = mean(V1, 'omitnan'); V2(isnan(V2)) = mean(V2, 'omitnan');
nSig = nnz(P < 0.05); nSigQ = nnz(bh_fdr(P) < 0.05);
end

function fig = fig_topo_bands(S, cfg, ~)
% Group power topographies per band (delta, theta, alpha) with the channel-wise "group p<0.05" map.
msg = hfo_check(S, true, 2);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
nm = hfo_names(cfg); g = [S.H.group];
bands = struct('name', {'Delta', 'Theta', 'Alpha'}, 'e', {[1 4], [4 8], [8 13]});
[~, cl] = band_db_matrix(S, [1 4]);
if ~has_locs(cl), disp('   No electrode positions: skipped.'); fig = []; return; end
fig = new_fig(cfg); set(fig, 'Position', [100 100 1100 1000]);
tl = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for b = 1:3
    e = bands(b).e;
    [labs, cl, M] = band_db_matrix(S, e); %#ok<ASGLU>
    [V1, V2, P, nSig, nSigQ] = group_maps(M, g);
    lim = [min([V1; V2]), max([V1; V2])]; if ~(lim(2) > lim(1)), lim = lim + [-1 1]; end
    ax1 = nexttile(tl); topo(ax1, V1, cl, lim, jet(256));
    title(ax1, sprintf('Spectrum - %s, %g-%g Hz (n=%d)', nm{1}, e(1), e(2), nnz(g == 1 & ~isnan(M(:, 1)'))), 'Interpreter', 'none', 'FontSize', 10);
    ax2 = nexttile(tl); topo(ax2, V2, cl, lim, jet(256));
    title(ax2, sprintf('Spectrum - %s, %g-%g Hz (n=%d)', nm{2}, e(1), e(2), nnz(g == 2 & ~isnan(M(:, 1)'))), 'Interpreter', 'none', 'FontSize', 10);
    cb = colorbar(ax2, 'eastoutside'); cb.Label.String = 'dB re 1 \muV^2/Hz';
    ax3 = nexttile(tl); topo_marks(ax3, cl, find(P < 0.05));
    title(ax3, sprintf('%s: group (p<0.05) param - %d ch, FDR %d', bands(b).name, nSig, nSigQ), 'FontSize', 10);
end
title(tl, 'N3 spectral power topographies per group; red squares = channels with a group difference (Welch t, uncorrected p < 0.05)', 'FontWeight', 'bold', 'FontSize', 11);
end

function fig = fig_erp_group(S, cfg, ~)
% Event-locked ERP: average of the 1-30 Hz EEG time-locked to every detected ripple (all channels), group comparison with p-map.
msg = hfo_check(S, true, 2);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
g = [S.H.group];
has = arrayfun(@(h) ~isempty(h.lock), S.H);
if nnz(has & g == 1) < 2 || nnz(has & g == 2) < 2
    disp('   Needs >= 2 files per group with ripple events (event-locked averages): skipped.'); fig = []; return
end
ref = find(has, 1); labs = S.H(ref).labels; cl = S.H(ref).chanlocs; t = S.H(ref).lockT * 1000;
Lk = nan(numel(S.H), numel(labs), numel(t));
for s = find(has)
    if numel(S.H(s).lockT) ~= numel(t), has(s) = false; continue; end
    [tf, loc] = ismember(lower(labs), lower(S.H(s).labels));
    tmp = nan(numel(labs), numel(t)); tmp(tf, :) = double(S.H(s).lock(loc(tf), :));
    Lk(s, :, :) = tmp;
end
nm = hfo_names(cfg);
want = {'Fz', 'Cz', 'Pz'}; [tf, ci] = ismember(lower(want), lower(labs));
ci = ci(tf); if isempty(ci), ci = 1:min(3, numel(labs)); end
W = cfg.lock.winsMs; nW = size(W, 1);
fig = new_fig(cfg); set(fig, 'Position', [100 100 1250 300 * (1 + nW) + 120]);
tl = tiledlayout(1 + nW, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
cols = group_colors();
for q = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    if q > numel(ci), axis(ax, 'off'); continue; end
    hl = gobjects(1, 2);
    for k = 1:2
        X = squeeze(Lk(has & g == k, ci(q), :));
        if size(X, 2) ~= numel(t), X = X'; end
        mu = mean(X, 1, 'omitnan'); n = size(X, 1);
        ci95 = t_crit_df(max(n - 1, 1)) * std(X, 0, 1, 'omitnan') / sqrt(n);
        fill(ax, [t fliplr(t)], [mu + ci95, fliplr(mu - ci95)], cols(k, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        hl(k) = plot(ax, t, mu, 'Color', cols(k, :), 'LineWidth', 1.8);
    end
    xline(ax, 0, 'k--'); yline(ax, 0, 'k:');
    for w = 1:nW, xregion_safe(ax, W(w, :)); end
    if cfg.negativeUp, set(ax, 'YDir', 'reverse'); end
    xlabel(ax, 'Time from ripple peak (ms)'); ylabel(ax, 'Amplitude (\muV)'); grid(ax, 'on');
    title(ax, sprintf('ERP at %s (mean, 95%% CI)', labs{ci(q)}));
    if q == 1, legend(ax, hl, nm, 'Location', 'best', 'FontSize', 8, 'Interpreter', 'none'); end
end
for w = 1:nW
    m = t >= W(w, 1) & t <= W(w, 2);
    Wm = nan(numel(S.H), numel(labs));
    for s = find(has), Wm(s, :) = mean(squeeze(Lk(s, :, m)), 2, 'omitnan')'; end
    Wm(~has, :) = NaN;
    [V1, V2, P, nSig, nSigQ] = group_maps(Wm, g);
    lim = max(abs([V1; V2])); if ~(lim > 0), lim = 1; end
    ax = nexttile(tl); topo(ax, V1, cl, [-lim lim], jet(256));
    title(ax, sprintf('ERP - %s, %g-%g ms', nm{1}, W(w, 1), W(w, 2)), 'Interpreter', 'none', 'FontSize', 10);
    ax = nexttile(tl); topo(ax, V2, cl, [-lim lim], jet(256));
    title(ax, sprintf('ERP - %s, %g-%g ms', nm{2}, W(w, 1), W(w, 2)), 'Interpreter', 'none', 'FontSize', 10);
    cb = colorbar(ax, 'eastoutside'); cb.Label.String = '\muV';
    ax = nexttile(tl); topo_marks(ax, cl, find(P < 0.05));
    title(ax, sprintf('group (p<0.05) param - %d ch, FDR %d', nSig, nSigQ), 'FontSize', 10);
end
title(tl, sprintf('Ripple-locked ERP (1-30 Hz, mean of %d / %d events per file at most): waveforms and scalp maps per group', cfg.lock.maxEvents, cfg.lock.maxEvents), 'FontWeight', 'bold', 'FontSize', 11);
end

%% ----------------------------------- DIPFIT (source localisation) -----------------------------------
function p = find_in_eeglab(name)
% Recursive search for a file inside the EEGLAB folder (plugins included); result is cached.
persistent cache
if isempty(cache), cache = containers.Map(); end
if isKey(cache, name), p = cache(name); return; end
p = '';
root = fileparts(which('eeglab'));
if ~isempty(root)
    d = dir(fullfile(root, '**', name));
    if ~isempty(d), p = fullfile(d(1).folder, d(1).name); end
end
cache(name) = p;
end

function [hdm, mri, elc] = dipfit_files()
hdm = find_in_eeglab('standard_vol.mat');
mri = find_in_eeglab('standard_mri.mat');
elc = find_in_eeglab('standard_1005.elc');
end

function [E, mrv] = dipfit_try(EEG, tf, comps, hdm, mri, elc)
% DIPFIT settings with coordinate transform tf, then one dipole per component.
addpath(fileparts(hdm));                                    % FieldTrip re-opens the head model by its bare file name, so its folder must be on the path
E = pop_dipfit_settings(EEG, 'hdmfile', hdm, 'coordformat', 'MNI', 'mrifile', mri, 'chanfile', elc, ...
    'coord_transform', tf, 'chansel', 1:EEG.nbchan);
E = pop_dipfit_gridsearch(E, comps, -80:20:80, -80:20:80, -20:20:80, 100);   % grid-search dipole fit (the non-linear refinement needs MATLAB's optimiser message files, which are missing here)
rv = nan(1, numel(comps));
for q = 1:numel(comps)
    r0 = E.dipfit.model(comps(q)).rv;
    if ~isempty(r0), rv(q) = r0(1); end
end
mrv = mean(rv(isfinite(rv)));
end

function D = dipfit_subject(file, cfg, dep, sIdx)
% One file: first N2/N3/REM intervals -> 1-40 Hz -> ICA -> ICLabel brain components -> DIPFIT single dipoles (standard BEM, MNI).
persistent bestTf
D = struct('name', '', 'group', 0, 'pos', zeros(0, 3), 'mom', zeros(0, 3), 'rv', zeros(0, 1), 'nComp', 0);
[~, D.name] = fileparts(file); D.group = assign_group(file, cfg);
say('--- DIPFIT: file %d (%s) ---', sIdx, D.name);
[hdm, mri, elc] = dipfit_files();
if isempty(hdm) || isempty(mri) || isempty(elc)
    error('DIPFIT head-model files not found inside the EEGLAB folder (dipfit plugin: standard_vol.mat, standard_mri.mat, standard_1005.elc).');
end
EEG = load_dataset(file, cfg, dep);
[EEG, ok] = stage_segments(EEG, file, cfg);
if ~ok && EEG.pnts / EEG.srate > 900, EEG = pop_select(EEG, 'time', [0 900]); end
EEG.event = []; EEG.urevent = [];
EEG = select_channels(EEG, cfg);
EEG = attach_locations(EEG, cfg);
if ~has_locs(EEG.chanlocs), error('No electrode positions: DIPFIT impossible.'); end
EEG = pop_resample(EEG, cfg.dipfit.fs);
EEG = pop_eegfiltnew(EEG, cfg.dipfit.bandpass(1), cfg.dipfit.bandpass(2));
EEG = pop_reref(EEG, []);
r = rank(double(EEG.data(:, 1:min(end, round(60 * EEG.srate)))));
args = {'icatype', 'runica', 'extended', 1};
if r < EEG.nbchan, args = [args, {'pca', r}]; end
EEG = pop_runica(EEG, args{:});
nIC = size(EEG.icaweights, 1); D.nComp = nIC;
comps = 1:nIC;
if dep.iclabel
    EEG = pop_iclabel(EEG, 'default');
    pb = EEG.etc.ic_classification.ICLabel.classifications(:, 1);
    [~, o] = sort(pb, 'descend');
    keep = o(pb(o) >= cfg.dipfit.brainProb);
    if numel(keep) < 3, keep = o(1:min(3, nIC)); end
    comps = sort(keep(1:min(numel(keep), cfg.dipfit.maxComps)))';
else
    comps = comps(1:min(nIC, cfg.dipfit.maxComps));
end
if isempty(bestTf)
    cand = {[0 0 0 0 0 -1.5708 1 1 1], [0 0 0 0 0 0 1 1 1], [0 0 0 0 0 1.5708 1 1 1], [0 0 0 0 0 3.1416 1 1 1]};
    sc = nan(1, numel(cand)); test = comps(1:min(4, numel(comps)));
    for q = 1:numel(cand)
        try, [~, sc(q)] = dipfit_try(EEG, cand{q}, test, hdm, mri, elc); catch ME, say('   DIPFIT transform %d failed: %s', q, ME.message); end
    end
    [best, qb] = min(sc);
    if ~isfinite(best), error('DIPFIT failed for all coordinate transforms.'); end
    bestTf = cand{qb};
    say('   DIPFIT coordinate transform chosen: [%s] (mean RV %.1f%% on test components)', num2str(bestTf), 100 * best);
end
E = dipfit_try(EEG, bestTf, comps, hdm, mri, elc);
for k = comps
    m = E.dipfit.model(k);
    if isempty(m.posxyz) || ~isfinite(m.rv), continue; end
    p = m.posxyz(1, :); mo = zeros(1, 3); if ~isempty(m.momxyz), mo = m.momxyz(1, :); end
    inside = abs(p(1)) < 85 && p(2) > -125 && p(2) < 90 && p(3) > -50 && p(3) < 95;
    if m.rv < cfg.dipfit.maxRV && inside
        D.pos(end+1, :) = p; D.mom(end+1, :) = mo(1:3); D.rv(end+1, 1) = m.rv; %#ok<AGROW>
    end
end
say('   %d of %d components fitted, %d dipole(s) kept (RV < %.0f%%, inside the brain)', numel(comps), nIC, size(D.pos, 1), 100 * cfg.dipfit.maxRV);
end

function mri = load_mri(f)
mri = [];
try
    M = load(f); fn = fieldnames(M);
    for i = 1:numel(fn)
        v = M.(fn{i});
        if isstruct(v) && isfield(v, 'anatomy') && isfield(v, 'transform'), mri = v; return; end
    end
catch
end
end

function img = mri_slice(mri, plane, val, a, b)
[A, B] = meshgrid(a, b);
n = numel(A);
switch plane
    case 'axial',    XYZ = [A(:), B(:), repmat(val, n, 1)];
    case 'sagittal', XYZ = [repmat(val, n, 1), A(:), B(:)];
    otherwise,       XYZ = [A(:), repmat(val, n, 1), B(:)];
end
ijk = round(mri.transform \ [XYZ'; ones(1, n)]);
dim = size(mri.anatomy);
ok = ijk(1, :) >= 1 & ijk(1, :) <= dim(1) & ijk(2, :) >= 1 & ijk(2, :) <= dim(2) & ijk(3, :) >= 1 & ijk(3, :) <= dim(3);
img = zeros(size(A));
img(ok) = double(mri.anatomy(sub2ind(dim, ijk(1, ok), ijk(2, ok), ijk(3, ok))));
img = img / max(img(:) + eps);
end

function fig = fig_dipfit(S, cfg, ~)
% Equivalent current dipoles of brain independent components per group, on the MNI template MRI (axial / sagittal / coronal).
if ~isfield(S, 'D') || isempty(S.D)
    disp('   No DIPFIT results (Fieldtrip-lite missing or DIPFIT failed): saving an explanatory placeholder figure.');
    fig = figure('Color', 'w', 'Position', [100 100 1100 600]);
    axes('Position', [0 0 1 1], 'Visible', 'off'); xlim([0 1]); ylim([0 1]);
    text(0.5, 0.62, 'DIPFIT source localisation: no dipoles available in this run', 'HorizontalAlignment', 'center', 'FontSize', 18, 'FontWeight', 'bold');
    text(0.5, 0.45, {'The EEGLAB plugin Fieldtrip-lite could not be installed automatically.', ...
        'Install it once (EEGLAB > File > Manage EEGLAB extensions > Fieldtrip-lite) and run the script again;', ...
        'this figure is then replaced by the dipole locations of both groups on the MNI template MRI.'}, 'HorizontalAlignment', 'center', 'FontSize', 13);
    return
end
g = [S.D.group];
if ~any(g == 1) || ~any(g == 2)
    disp('   DIPFIT results are needed for both groups: skipped.'); fig = []; return
end
[~, mriFile] = dipfit_files(); mri = load_mri(mriFile);
nm = hfo_names(cfg);
fig = new_fig(cfg); set(fig, 'Position', [100 100 1300 850]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
views = {'axial', 'sagittal', 'coronal'};
vtxt = {'Axial (top view)', 'Sagittal (side view)', 'Coronal (back view)'};
for k = 1:2
    idxs = find(g == k);
    P = vertcat(S.D(idxs).pos); Mo = vertcat(S.D(idxs).mom); rv = vertcat(S.D(idxs).rv);
    cnt = arrayfun(@(i) size(S.D(i).pos, 1), idxs);
    sid = repelem(1:numel(idxs), cnt)'; sid = sid(:);
    cmap = hsv(max(numel(idxs), 1));
    nL = nnz(P(:, 1) < 0); nR = nnz(P(:, 1) > 0); ai = (nL - nR) / max(nL + nR, 1);
    for v = 1:3
        ax = nexttile(tl); hold(ax, 'on');
        switch v
            case 1, a = -90:2:90;   b = -126:2:90;  c1 = 1; c2 = 2; sv = 15;
            case 2, a = -126:2:90;  b = -72:2:108;  c1 = 2; c2 = 3; sv = 0;
            otherwise, a = -90:2:90; b = -72:2:108; c1 = 1; c2 = 3; sv = 0;
        end
        if ~isempty(mri)
            img = mri_slice(mri, views{v}, sv, a, b);
            imagesc(ax, a, b, img); colormap(ax, gray(256)); set(ax, 'YDir', 'normal');
        end
        for i = 1:size(P, 1)
            col = cmap(sid(i), :);
            u = Mo(i, :); if norm(u) > 0, u = 14 * u / norm(u); else, u = [0 0 0]; end
            plot(ax, [P(i, c1) P(i, c1) + u(c1)], [P(i, c2) P(i, c2) + u(c2)], '-', 'Color', col, 'LineWidth', 2.2);
            plot(ax, P(i, c1), P(i, c2), 'o', 'MarkerFaceColor', col, 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
        end
        axis(ax, 'equal'); xlim(ax, [a(1) a(end)]); ylim(ax, [b(1) b(end)]);
        set(ax, 'XTick', [], 'YTick', []);
        if v == 1
            title(ax, sprintf('%s - %s: %d dipoles, %d patients', vtxt{v}, nm{k}, size(P, 1), numel(idxs)), 'Interpreter', 'none', 'FontSize', 10);
            text(ax, a(1) + 3, b(1) + 6, sprintf('L/R = %d/%d (AI %+.2f), mean RV %.1f%%', nL, nR, ai, 100 * mean(rv)), 'Color', 'y', 'FontSize', 8, 'FontWeight', 'bold');
            text(ax, a(1) + 3, 0, 'L', 'Color', 'w', 'FontWeight', 'bold'); text(ax, a(end) - 8, 0, 'R', 'Color', 'w', 'FontWeight', 'bold');
        else
            title(ax, vtxt{v}, 'FontSize', 10);
        end
    end
end
title(tl, 'DIPFIT source localisation: one dipole per brain independent component (colour = patient, stick = moment direction)', 'FontWeight', 'bold', 'FontSize', 11);
end

%% ------------------------------------ BIOMARKERS AND PIPELINE SUMMARY ------------------------------------
function a = auc_rank(x, y)
% Probability that a random value of x exceeds a random value of y (ties count half) = ROC AUC for "higher in group 1".
x = x(isfinite(x)); y = y(isfinite(y));
if isempty(x) || isempty(y), a = NaN; return; end
a = mean(x(:) > y(:)', 'all') + 0.5 * mean(x(:) == y(:)', 'all');
end

function fig = fig_biomarkers(S, cfg, ~)
% Candidate biomarkers ranked by effect size and AUC; also writes the CSV tables used in the report.
msg = hfo_check(S, true, 2);
if ~isempty(msg), disp(['   ' msg]); fig = []; return; end
rng(9, 'twister');
nm = hfo_names(cfg); g = [S.H.group];
M = hfo_metrics(S, cfg);
if isfield(S, 'D') && ~isempty(S.D)                      % source-level biomarker: left-right asymmetry of the fitted dipoles
    ai = nan(numel(S.H), 1);
    for s = 1:numel(S.H)
        d = find(strcmp({S.D.name}, S.H(s).name), 1);
        if ~isempty(d) && size(S.D(d).pos, 1) >= 2
            nL = nnz(S.D(d).pos(:, 1) < 0); nR = nnz(S.D(d).pos(:, 1) > 0); ai(s) = (nL - nR) / (nL + nR);
        end
    end
    M(end+1) = struct('name', 'Dipole L/R asymmetry index', 'v', ai);
end
n = numel(M); G = nan(n, 3); P = nan(n, 1); PP = nan(n, 1); A = nan(n, 1); D = nan(n, 3); M1 = nan(n, 1); M2 = nan(n, 1);
for i = 1:n
    st = two_group_stats(M(i).v(g == 1), M(i).v(g == 2), cfg.hfo.nPerm);
    G(i, :) = [st.g st.glo st.ghi]; P(i) = st.p; PP(i) = st.pperm; D(i, :) = [st.diff st.lo st.hi]; M1(i) = st.m1; M2(i) = st.m2;
    A(i) = auc_rank(M(i).v(g == 1), M(i).v(g == 2));
end
Q = bh_fdr(P);
% ---- tables for the report ----
try
    T = table(string({S.H.name}'), g(:), 'VariableNames', {'Patient', 'Group'});
    T.Group_name = string(nm(g))';
    for i = 1:n, T.(matlab.lang.makeValidName(M(i).name)) = M(i).v; end
    writetable(T, fullfile(cfg.outDir, 'Table_PerPatient_Metrics.csv'));
    T2 = table(string({M.name}'), M1, M2, D(:, 1), D(:, 2), D(:, 3), P, PP, Q, G(:, 1), G(:, 2), G(:, 3), A, ...
        'VariableNames', {'Biomarker', 'Mean_group1', 'Mean_group2', 'Diff', 'Diff_CI_low', 'Diff_CI_high', 'p_Welch', 'p_perm', 'q_FDR', 'Hedges_g', 'g_CI_low', 'g_CI_high', 'AUC_group1_higher'});
    writetable(T2, fullfile(cfg.outDir, 'Table_Biomarker_Statistics.csv'));
    say('   CSV tables written: Table_PerPatient_Metrics.csv, Table_Biomarker_Statistics.csv');
catch ME
    say('   CSV export failed: %s', ME.message);
end
[~, o] = sort(abs(G(:, 1)), 'descend', 'MissingPlacement', 'last');
o = o(isfinite(G(o, 1))); o = o(1:min(12, numel(o)));
k = numel(o); y = k:-1:1;
fig = new_fig(cfg); set(fig, 'Position', [100 100 1450 760]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
for j = 1:k
    i = o(j);
    if Q(i) < 0.05, c = [0.85 0.2 0.15]; elseif P(i) < 0.05, c = [0.93 0.55 0.1]; else, c = [0.35 0.35 0.35]; end
    plot(ax, G(i, 2:3), [y(j) y(j)], '-', 'Color', c, 'LineWidth', 2);
    plot(ax, G(i, 1), y(j), 'o', 'MarkerFaceColor', c, 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
end
xline(ax, 0, 'k--'); set(ax, 'YTick', 1:k, 'YTickLabel', fliplr({M(o).name}), 'TickLabelInterpreter', 'none'); ylim(ax, [0.5 k + 0.5]); grid(ax, 'on');
xlabel(ax, sprintf('Hedges g (95%% CI), + = higher in %s', nm{1}), 'Interpreter', 'none'); title(ax, 'Effect size (red: FDR q < 0.05, orange: p < 0.05)', 'FontSize', 10);
ax = nexttile(tl); hold(ax, 'on');
barh(ax, y, A(o), 0.6, 'FaceColor', [0.45 0.6 0.8]); xline(ax, 0.5, 'k--');
for j = 1:k, text(ax, A(o(j)) + 0.01, y(j), sprintf('%.2f', A(o(j))), 'FontSize', 9, 'VerticalAlignment', 'middle'); end
set(ax, 'YTick', []); ylim(ax, [0.5 k + 0.5]); xlim(ax, [0 1.1]); grid(ax, 'on');
xlabel(ax, 'AUC (1 = perfect, 0.5 = chance, < 0.5 = higher in the other group)'); title(ax, 'Single-biomarker discrimination (ROC AUC)', 'FontSize', 10);
ax = nexttile(tl); axis(ax, 'off');
L = {sprintf('%-30s %6s %7s %6s %5s', 'Biomarker', 'g', 'p', 'q', 'AUC')};
for j = 1:min(k, 10)
    i = o(j); nmj = M(i).name; if numel(nmj) > 30, nmj = [nmj(1:28) '..']; end
    L{end+1} = sprintf('%-30s %6.2f %7.3f %6.3f %5.2f', nmj, G(i, 1), P(i), Q(i), A(i)); %#ok<AGROW>
end
sg = find(Q < 0.05);
if isempty(sg)
    L{end+1} = ''; L{end+1} = 'No biomarker survives FDR correction:'; L{end+1} = 'results with p < 0.05 are exploratory.';
else
    L{end+1} = ''; L{end+1} = ['Significant after FDR: ' strjoin({M(sg).name}, '; ')];
end
text(ax, 0, 1, strjoin(L, newline), 'VerticalAlignment', 'top', 'FontName', 'Courier New', 'FontSize', 8, 'Interpreter', 'none');
title(ax, sprintf('%s (n=%d) vs %s (n=%d)', nm{1}, nnz(g == 1), nm{2}, nnz(g == 2)), 'Interpreter', 'none', 'FontSize', 10);
title(tl, 'Candidate EEG biomarkers of epilepsy type (ripple HFO, N3 spectral power, connectivity, source asymmetry)', 'FontWeight', 'bold', 'FontSize', 11);
end

function fig = fig_pipeline(S, cfg, ~)
% Data-extraction and processing pipeline, with the per-patient data actually used (and CSV / parameter files for the report).
if ~isfield(S, 'H') || isempty(S.H)
    disp('   No HFO data: skipped.'); fig = []; return
end
fig = new_fig(cfg); set(fig, 'Position', [100 100 1400 950]);
ax = axes(fig, 'Position', [0.01 0.36 0.98 0.62]); hold(ax, 'on'); axis(ax, [0 100 0 60]); axis(ax, 'off');
mkbox = @(x, y, w, h, txt, col) [rectangle(ax, 'Position', [x y w h], 'Curvature', 0.12, 'FaceColor', col, 'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 1.2), ...
    text(ax, x + w / 2, y + h / 2, txt, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', 8.5, 'Interpreter', 'none')];
arr = @(x1, y1, x2, y2) quiver(ax, x1, y1, x2 - x1, y2 - y1, 0, 'k', 'LineWidth', 1.4, 'MaxHeadSize', 1.2);
c1 = [0.85 0.92 1]; c2 = [0.88 1 0.88]; c3 = [1 0.93 0.82]; c4 = [0.95 0.88 1];
mkbox(2, 46, 29, 12, sprintf('1. DATA EXTRACTION\nOpenNeuro ds003555 (Cserpan 2021)\n30 children, 23-ch scalp EDF, 1024 Hz\nresumable download of the early-night part'), c1);
mkbox(35, 46, 29, 12, sprintf('2. READ + CHANNELS\nMATLAB edfread -> EEGLAB structure\n19 scalp 10-20 channels\n(A1, A2, T1, T2 removed), positions: 10-5 cap'), c1);
mkbox(68, 46, 30, 12, sprintf('3. SLEEP STAGING (expert)\nderivatives/DataIntervals.tsv\nN2 / N3 / REM intervals (5 min each)\ngroups: focal vs generalized (Table 1)'), c1);
arr(31, 52, 35, 52); arr(64, 52, 68, 52);
mkbox(2, 24, 29, 16, sprintf('4a. GENERIC PIPELINE (Fig 1-15, 29)\nresample 250 Hz, %s Hz band-pass,\n%g Hz notch, average reference,\nICA + ICLabel (Muscle/Eye removed),\n2-s epochs: ERP, ERSP/ITC, connectivity,\nregularised LDA', mat2str(cfg.bandpass), cfg.notchHz), c2);
mkbox(35, 24, 29, 16, sprintf('4b. HFO / N3 PIPELINE (Fig 16-28, 30, 31, 33)\nN3 blocks, mains-harmonic notch,\n%g-%g Hz band-pass, Hilbert envelope,\nthreshold mean + %g SD, %g-%g ms, >= %d peaks,\nartefact rejection, rate / amplitude /\nduration / frequency, N3 PSD, coherence', cfg.hfo.band(1), cfg.hfo.band(2), cfg.hfo.thrSD, cfg.hfo.minDurMs, cfg.hfo.maxDurMs, cfg.hfo.minPeaks), c3);
mkbox(68, 24, 30, 16, sprintf('4c. SOURCE PIPELINE (Fig 32)\n%g-%g Hz, ICA, ICLabel brain >= %.1f,\nDIPFIT (standard BEM, MNI template),\nsingle dipole per component,\nkeep RV < %.0f%% and inside the brain', cfg.dipfit.bandpass(1), cfg.dipfit.bandpass(2), cfg.dipfit.brainProb, 100 * cfg.dipfit.maxRV), c4);
arr(16, 46, 16, 40); arr(49, 46, 49, 40); arr(83, 46, 83, 40);
mkbox(2, 4, 29, 14, sprintf('5. STATISTICS\nWelch t-test, permutation test (%d),\nHedges g with 95%% CI, Benjamini-Hochberg FDR,\nchannel-wise group p-maps', cfg.hfo.nPerm), c1);
mkbox(35, 4, 29, 14, sprintf('6. CLASSIFICATION\nregularised LDA, repeated stratified\n%d-fold CV x %d, permutation test on AUC', cfg.hfo.kfold, cfg.hfo.nRepeat), c1);
mkbox(68, 4, 30, 14, sprintf('7. OUTPUTS\nFigures 1-34 (PNG %d dpi + .fig),\nCSV tables, Methods_Parameters.txt,\nrun_log.txt', cfg.dpi), c1);
arr(16, 24, 16, 18); arr(49, 24, 49, 18); arr(83, 24, 83, 18);
title(ax, 'Data extraction and processing pipeline', 'FontWeight', 'bold', 'FontSize', 13);
% ---- table of the data actually used ----
nm = hfo_names(cfg);
ax2 = axes(fig, 'Position', [0.01 0.01 0.98 0.33]); axis(ax2, 'off');
nH = numel(S.H);
rows = cell(nH, 1);
for s = 1:nH
    h = S.H(s);
    rows{s} = sprintf('%-9s %-4s N3 %5.1f min  %5d ripples  %5.2f /min/ch', strrep(h.name, '_ses-01_task-hfo_eeg', ''), ternary_s(h.group == 2, 'GEN', 'FOC'), h.n3min, numel(h.evCh), mean(h.rate));
end
half = ceil(nH / 2);
text(ax2, 0.0, 1, strjoin(rows(1:half), newline), 'VerticalAlignment', 'top', 'FontName', 'Courier New', 'FontSize', 7.5, 'Interpreter', 'none');
if nH > half, text(ax2, 0.5, 1, strjoin(rows(half + 1:end), newline), 'VerticalAlignment', 'top', 'FontName', 'Courier New', 'FontSize', 7.5, 'Interpreter', 'none'); end
text(ax2, 0, 0, sprintf('%d recordings used: %d %s, %d %s (FOC = focal, GEN = generalized).  N3 source: expert scoring in DataIntervals.tsv.', nH, nnz([S.H.group] == 1), nm{1}, nnz([S.H.group] == 2), nm{2}), ...
    'VerticalAlignment', 'bottom', 'FontSize', 9, 'FontWeight', 'bold', 'Interpreter', 'none');
% ---- files for the methods section ----
try
    T = table(string({S.H.name}'), [S.H.group]', [S.H.fs]', [S.H.n3min]', arrayfun(@(h) numel(h.evCh), S.H)', arrayfun(@(h) mean(h.rate), S.H)', string({S.H.n3source}'), ...
        'VariableNames', {'Patient', 'Group', 'Fs_Hz', 'N3_minutes', 'Ripple_events', 'Rate_per_min_per_channel', 'N3_source'});
    writetable(T, fullfile(cfg.outDir, 'Table_DataExtraction.csv'));
    fid = fopen(fullfile(cfg.outDir, 'Methods_Parameters.txt'), 'w');
    fprintf(fid, 'EEG analysis parameters (ripplecortex.m)\n\n');
    fprintf(fid, 'Dataset: OpenNeuro ds003555 v1.0.1 (Cserpan et al., 2021, Brain Communications)\nBand-pass (generic): %s Hz; notch %g Hz; reference %s; resample %d Hz\n', mat2str(cfg.bandpass), cfg.notchHz, strjoin(cellstr(cfg.reref), ','), cfg.resampleTo);
    fprintf(fid, 'ICA: %s, ICLabel Muscle/Eye threshold %.2f / %.2f\nEpochs: %s s, baseline %s ms, rejection +/-%g uV\n', cfg.ica.method, cfg.ica.muscleThr, cfg.ica.eyeThr, mat2str(cfg.epochSec), mat2str(cfg.baselineMs), cfg.epochRejectUV);
    fprintf(fid, 'HFO: band %s Hz, threshold mean+%g SD, duration %g-%g ms, min peaks %d, artefact fraction %.2f, merge %g ms\n', mat2str(cfg.hfo.band), cfg.hfo.thrSD, cfg.hfo.minDurMs, cfg.hfo.maxDurMs, cfg.hfo.minPeaks, cfg.hfo.maxChanFrac, cfg.hfo.mergeMs);
    fprintf(fid, 'Event-locked ERP: band-pass %s Hz, window -%g..+%g s, at most %d events per file\n', mat2str(cfg.lock.bandpass), cfg.lock.preSec, cfg.lock.postSec, cfg.lock.maxEvents);
    fprintf(fid, 'DIPFIT: band-pass %s Hz, ICLabel brain >= %.2f, RV < %.2f, standard BEM (MNI)\n', mat2str(cfg.dipfit.bandpass), cfg.dipfit.brainProb, cfg.dipfit.maxRV);
    fprintf(fid, 'Statistics: Welch t-test, permutation (%d), Hedges g, Benjamini-Hochberg FDR; classification: regularised LDA, %d-fold CV x %d repeats\n', cfg.hfo.nPerm, cfg.hfo.kfold, cfg.hfo.nRepeat);
    fprintf(fid, 'Groups (Table 1 of Cserpan 2021): generalized = patients %s, all others focal\n', mat2str(cfg.generalizedIds));
    fclose(fid);
    say('   Written: Table_DataExtraction.csv, Methods_Parameters.txt');
catch ME
    say('   Table export failed: %s', ME.message);
end
end

function s = ternary_s(c, a, b)
if c, s = a; else, s = b; end
end
