%General Protocol to convert a .log file to .mat from Presentation


%% Matching Pennies Phase 2: pure predictive

% Get the current directory
% cd 'G:\logfile 9.13\all logfiles\MP_WSLS\KO'
cd 'G:\logfile 9.13\all logfiles\mp\KO\data'
currentDir = pwd;

% Get information about all files and folders in the current directory
contents = dir;

% Initialize an empty cell array to store folder names with full paths
folderPaths = {};

% Iterate through each item in the directory
for i = 1:length(contents)
    % Check if the item is a folder (excluding '.' and '..' for current and parent directories)
    if contents(i).isdir && ~strcmp(contents(i).name, '.') && ~strcmp(contents(i).name, '..')
        % Create the full path by combining the current directory and folder name
        %fullPath = fullfile(currentDir, contents(i).name,'Experiment\Phase2');
        fullPath = fullfile(currentDir, contents(i).name);
        
        % Add the full path to the cell array
        folderPaths = [folderPaths, fullPath];
    end
end

for i=length(folderPaths)
a=makeDataIndex(folderPaths{i},folderPaths{i});
test=MP_createBehMatFiles_LS(a);
MP_determineBehCriteria_sessions(test)
dataIndex=test;

nFiles = size(dataIndex,1);
    for ii = 1:nFiles
        fullfilePath = fullfile(dataIndex.BehPath{ii},[dataIndex.LogFileName{ii}(1:end-4),'_beh.mat']);
        savematpath = fullfile(dataIndex.BehPath{ii},[dataIndex.LogFileName{ii}(1:end-4)]);
        load(fullfilePath);
        MP_session_MultipleSessions(dataIndex.DataType{ii},fullfilePath,dataIndex.BehPath{ii},fullfile(dataIndex.LogFilePath{ii}), savematpath)
    
    end
end

%% Matching Pennies Phase 3: Predictive + Alt
clear

%This path should be the path with all the folder containing .log files 

cd 'G:\logfile 9.13\all logfiles\MP_ALT\WT'
% Get the current directory
currentDir = pwd;

% Get information about all files and folders in the current directory
contents = dir;

% Initialize an empty cell array to store folder names with full paths
folderPaths = {};

% Iterate through each item in the directory
for i = 1:length(contents)
    % Check if the item is a folder (excluding '.' and '..' for current and parent directories)
    if contents(i).isdir && ~strcmp(contents(i).name, '.') && ~strcmp(contents(i).name, '..')
        % Create the full path by combining the current directory and folder name
        fullPath = fullfile(currentDir, contents(i).name);

        % Add the full path to the cell array
        folderPaths = [folderPaths, fullPath];
    end
end

for i=1:length(folderPaths)

    a=makeDataIndex(folderPaths{i},folderPaths{i});

    test=MP_createBehMatFiles_MPSessions(a);
    MP_determineBehCriteria_sessions(test)
    dataIndex_MP=test;

    test1=MP_createBehMatFiles_AltSessions(a);
    MP_determineBehCriteria_sessions(test1)
    dataIndex_Alt=test1;

    nFiles = size(dataIndex_MP,1);
    for ii = 1:nFiles
        fullfilePath = fullfile(dataIndex_MP.BehPath{ii},[dataIndex_MP.LogFileName{ii}(1:end-4),'_MP_beh.mat']);
        savematpath = fullfile(dataIndex_MP.BehPath{ii},[dataIndex_MP.LogFileName{ii}(1:end-4),'_MP']);
        load(fullfilePath);
        MP_session_MultipleSessions(dataIndex_MP.DataType{ii},fullfilePath,dataIndex_MP.BehPath{ii},fullfile(dataIndex_MP.LogFilePath{ii}), savematpath)


        fullfilePath = fullfile(dataIndex_Alt.BehPath{ii},[dataIndex_Alt.LogFileName{ii}(1:end-4),'_alt_beh.mat']);
        savematpath = fullfile(dataIndex_Alt.BehPath{ii},[dataIndex_Alt.LogFileName{ii}(1:end-4),'_alt']);
        load(fullfilePath);
        MP_session_MultipleSessions(dataIndex_Alt.DataType{ii},fullfilePath,dataIndex_Alt.BehPath{ii},fullfile(dataIndex_Alt.LogFilePath{ii}), savematpath)
    end

end

%% Matching Pennies Phase 3: Predictive + WSLS
clear 
cd 'G:\logfile 9.13\all logfiles\MP_WSLS\WT'

% Get the current directory
currentDir = pwd;

% Get information about all files and folders in the current directory
contents = dir;

% Initialize an empty cell array to store folder names with full paths
folderPaths = {};

% Iterate through each item in the directory
for i = 1:length(contents)
    % Check if the item is a folder (excluding '.' and '..' for current and parent directories)
    if contents(i).isdir && ~strcmp(contents(i).name, '.') && ~strcmp(contents(i).name, '..')
        % Create the full path by combining the current directory and folder name
        fullPath = fullfile(currentDir, contents(i).name);
        
        % Add the full path to the cell array
        folderPaths = [folderPaths, fullPath];
    end
end
for i=1:(length(folderPaths)-1)
    a=makeDataIndex(folderPaths{i},folderPaths{i});

    test=MP_createBehMatFiles_MPSessions(a);
    MP_determineBehCriteria_sessions(test)
    dataIndex_MP=test;

    test1=MP_createBehMatFiles_WSLSSessions(a);
    MP_determineBehCriteria_sessions(test1)
    dataIndex_WSLS=test1;

    nFiles = size(dataIndex_MP,1);
    for ii = 1:nFiles
        fullfilePath = fullfile(dataIndex_MP.BehPath{ii},[dataIndex_MP.LogFileName{ii}(1:end-4),'_MP_beh.mat']);
        savematpath = fullfile(dataIndex_MP.BehPath{ii},[dataIndex_MP.LogFileName{ii}(1:end-4),'_MP']);
        load(fullfilePath);
        MP_session_MultipleSessions(dataIndex_MP.DataType{ii},fullfilePath,dataIndex_MP.BehPath{ii},fullfile(dataIndex_MP.LogFilePath{ii}), savematpath)

        fullfilePath = fullfile(dataIndex_WSLS.BehPath{ii},[dataIndex_WSLS.LogFileName{ii}(1:end-4),'_WSLS_beh.mat']);
        savematpath = fullfile(dataIndex_WSLS.BehPath{ii},[dataIndex_WSLS.LogFileName{ii}(1:end-4),'_WSLS']);
        load(fullfilePath);
        MP_session_MultipleSessions(dataIndex_WSLS.DataType{ii},fullfilePath,dataIndex_WSLS.BehPath{ii},fullfile(dataIndex_WSLS.LogFilePath{ii}), savematpath)
    end
end