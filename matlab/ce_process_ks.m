function cell_metrics = ce_process_ks(basepath, varargin)
% CE_PROCESS_KS  Run CellExplorer on a session sorted with kswrapper (Kilosort4) and curated in Phy.
%
%   cell_metrics = ce_process_ks('D:\G3_data\2026_04_09_ks')
%   cell_metrics = ce_process_ks(basepath, 'labels', {'good','mua'}, 'lsb', 0.195, 'showGUI', true)
%   ce_process_ks(basepath, 'openCellExplorer', false)       % batch use: compute and save only
%
% Why this exists: (1) CellExplorer guesses the session name from the first *.xml in the
% folder. The day folders also hold per-recording files (2026-04-09_..._rec01.xml), which
% sort first, so it builds a session for 'rec01' that has no .dat and no sorting.
% (2) CellExplorer's sessionTemplate looks for the results with dir('Kilosort_*').
% On Windows that match is case-insensitive, so it also picks up the wrapper's
% kilosort_wrapper.log file, and it cannot cope with more than one match. It then
% fails to find the sorting. Once a <basename>.session.mat has been saved without a
% sorting, every later run reuses that file and keeps failing.
% This function picks the newest Kilosort_* FOLDER that holds spike_times.npy, writes
% it into session.spikeSorting, and reloads the spikes from the current Phy labels.
%
% Options
%   'labels'            unit labels to load (default {'good'})
%   'lsb'               uV per bit (default 0.195, Intan)
%   'showGUI'           show the session GUI before processing (default false)
%   'openCellExplorer'  open CellExplorer when done (default true)
%   'npyPath'           folder with readNPY.m (default ~\Documents\Github\npy-matlab)

p = inputParser;
addRequired(p, 'basepath', @(x) ischar(x) || isstring(x));
addParameter(p, 'labels', {'good'}, @iscell);
addParameter(p, 'lsb', 0.195, @isnumeric);
addParameter(p, 'showGUI', false, @islogical);
addParameter(p, 'openCellExplorer', true, @islogical);
home = getenv('USERPROFILE'); if isempty(home), home = getenv('HOME'); end   % Windows / macOS
addParameter(p, 'npyPath', fullfile(home, 'Documents', 'Github', 'npy-matlab'), @ischar);
parse(p, basepath, varargin{:});
o = p.Results;

basepath = char(basepath);
if ~exist(basepath, 'dir'), error('Folder not found: %s', basepath); end
[~, basename] = fileparts(basepath);

% readNPY (npy-matlab) is required to read the Phy files
if ~exist('readNPY', 'file')
    if exist(o.npyPath, 'dir')
        addpath(genpath(o.npyPath));
    else
        error('readNPY.m not found. Add npy-matlab to the MATLAB path (https://github.com/kwikteam/npy-matlab).');
    end
end

% newest Kilosort_* folder (directories only) that contains a finished sort
d = dir(fullfile(basepath, 'Kilosort_*'));
d = d([d.isdir]);
d = d(arrayfun(@(x) exist(fullfile(basepath, x.name, 'spike_times.npy'), 'file') == 2, d));
if isempty(d)
    error('No Kilosort_* folder with spike_times.npy in %s', basepath);
end
names = sort({d.name});
ksFolder = names{end};
fprintf('%s: using %s\n', basename, ksFolder);

% session struct: reuse an existing one, but always replace its spike sorting entry
if exist(fullfile(basepath, [basename '.session.mat']), 'file')
    session = loadSession(basepath, basename);
else
    session = struct();
    session.general.name = basename;
end
session.general.basePath = basepath;
session.general.name = basename;
session.spikeSorting = {};
session.spikeSorting{1}.relativePath = ksFolder;
session.spikeSorting{1}.format = 'Phy';
session.spikeSorting{1}.method = 'KiloSort4';
session.spikeSorting{1}.channels = [];
session.spikeSorting{1}.manuallyCurated = 1;
session.spikeSorting{1}.notes = 'kswrapper + autocurate + Phy';

% basename passed explicitly: CellExplorer otherwise takes the FIRST .xml in the folder
% (e.g. 2026-04-09_..._rec01.xml, which sorts before 2026_04_09_ks.xml)
session = sessionTemplate(session, 'basename', basename, 'showGUI', o.showGUI);   % fills extracellular info from <basename>.xml
session.extracellular.leastSignificantBit = o.lsb;
saveStruct(session);

% spikes reloaded from the current Phy labels (the cached .spikes.cellinfo.mat may be stale)
spikes = loadSpikes('session', session, 'labelsToRead', o.labels, 'forceReload', true, 'LSB', o.lsb);
fprintf('%s: %d units loaded (%s)\n', basename, spikes.numcells, strjoin(o.labels, ', '));

cell_metrics = ProcessCellMetrics('session', session, 'spikes', spikes, 'showGUI', false, ...
    'forceReloadSpikes', false, 'manualAdjustMonoSyn', false);

if o.openCellExplorer
    CellExplorer('metrics', cell_metrics);
end
end
