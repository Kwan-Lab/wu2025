%% fit the linear regression model per session
% new analysis: add a new regression factor
clear
close all
%
% load behavior files



for k = 1:4 %length(folderNames)
    rootDir = 'G:\mp imaging data\imaging\KO\IT';  % Change to your main folder path
contents = dir(rootDir);

isFolder = [contents.isdir];
folderNames = {contents(isFolder).name};
folderNames = folderNames(~ismember(folderNames, {'.', '..'}));
    sub = dir(rootDir);
    subfolderPath = fullfile(rootDir, folderNames{k});
    disp(['Opening folder: ', subfolderPath]);
    cd(subfolderPath)
    % Do your processing here, e.g.:
    % files = dir(fullfile(subfolderPath, '*.mat'));
files = dir(subfolderPath);
isFolder = [files.isdir];
fileNames = {files(isFolder).name};  % folders
fileNames = fileNames(~ismember(fileNames, {'.', '..'}));
for z =1:length(fileNames)
cd(fileNames{z})

% Get list of files in the current folder matching 'beh_cut'
files = dir('*_beh_cut*');

if ~isempty(files)
    % Take the first matching file
    logfile = files(1).name;
    
    % Load the file
    load(logfile);
    
    % Display confirmation
    disp(['Loaded file: ', logfile]);
else
    disp('No file containing "beh_cut" found in this folder.');
end

% load dFF files
load("dff_and_beh_mp.mat");
load("celldff.mat");
load("triggerTime.mat");
% save the original trialDat
all_trialData = trialData;
all_trials = trials;

% variables in the LG model

params=[];

%first predictor is action value
%C(n)
params.trigEvent = stats.c(:,1);
% dummycode left: -1, right 1
%R(n):0 no reward; 1 reward
params.trigEvent2 = stats.r(:,1);
%C(n)*R(n)
params.trigEvent3 = params.trigEvent .* params.trigEvent2; % interaction term
% C(n-1)
params.trigEvent4= [NaN; params.trigEvent(1:end-1,1)];
% R(n-1)
params.trigEvent5 = [NaN;params.trigEvent2(1:end-1)];
% C(n-1)*R(n-1)
params.trigEvent6 = params.trigEvent4 .* params.trigEvent5;
% Session Type: MP or WSLS; MP 1; WSLS -1;
params.trigEvent7 = mp_trial_logical(1:length(stats.r));
% Session Type x Cn: -1 or 0/
params.trigEvent8 = params.trigEvent7 .* params.trigEvent;
% Session Type x R(n): 
params.trigEvent9 = params.trigEvent7 .* params.trigEvent2;
% C(n+1)
params.trigEvent10= [params.trigEvent(2:end);NaN];
% R(n+1)
params.trigEvent11 = [params.trigEvent2(2:end);NaN];
% C(n+1)*R(n+1)
params.trigEvent12 = params.trigEvent10 .* params.trigEvent11;

% make matrix
RL_event = concat_event(params);

params.trigTime = all_trialData.cueTimes;
params.xtitle = 'Time from cue (s)';
params.window = [-2:1/30:6];
params.nback = 1;       %how many trials back to regress against
params.pvalThresh = 0.01;   %p-value for coefficient be considered significant
params.interaction = true;
params.ifplot = 1;

%only perform analysis on this subset of trials
fieldname={'go'};
trialMask = getMask(all_trials,fieldname);
tlabel={'C(n)','R(n)','C(n)xR(n)','C(n-1)','R(n-1)', 'C(n-1)xR(n-1)','Strategy','Strategy x C(n)','Strategy x R(n)','C(n+1)','R(n+1)', 'C(n+1)xR(n+1)'};

% multiple linear regression
% check trigTime, need to align later

for i = 1:numel(cells.dFF) % number of ROIs
    reg_cr(i)=linear_regr( cells.dFF{1,i}, actualTriggerTimes', RL_event, params.trigTime(1:length(stats.c)), trialMask, params); 
end

%% save
save 'linear_rsq_new.mat' reg_cr tlabel params
clearvars -except fileNames folderNames k z 
cd ..
end
cd ..
%% confirm 
end