% Set path

clear
dirs = ['G:\mp imaging data\imaging\KO\PT\M4889\0812WSLS\ROI_total_100cor.tif'];
cd('G:\mp imaging data\imaging\KO\PT\M4889\0812WSLS\ROI_total_100cor.tif');
root_dir = ['G:\mp imaging data\imaging\KO\PT\M4889\0812WSLS'];
expData = dir('*cell0*')
savematpath = 'G:\mp imaging data\imaging\KO\PT\M4889\0812WSLS';

%% set directory
cd ..
%cd ..
temp = dir(root_dir); %Edit to specify data directories
data_dirs = {temp.name};
temp = ~(strcmp(data_dirs,'.') | strcmp(data_dirs,'..'));
data_dirs = data_dirs(temp); %remove '.' and '..' from directory list
disp('Directories for movement correction:');
disp(data_dirs');

%% calculate neuropil and combine them together
radii = [2;3];% inner and outer radius
% temp_Y2 = read_file(data_dirs{end-10});% read the 100cor file
tc_cellf = [];
celldir = 'G:\mp imaging data\imaging\KO\PT\M4889\0812WSLS\ROI_total_100cor.tif';

temp_Y2 = read_file(data_dirs{end-3});
cd(celldir);
cellf1 = NaN(length(expData),size(temp_Y2,3));
for i = 1:length(expData)% number of ROI
    load(expData(i).name); % load info from cell00x.mat
    %calculate cellf for the second part first
    for t=1:size(temp_Y2,3)% number of time frames in second half
        cellf1(i,t) = sum(temp_Y2(:,:,t).*double(bw),"all"); %Pre-20018b syntax for back-compatibility
    end
    cellf1(i,:) = 3+(cellf1(i,:)/sum(sum(bw)));
    [FNeuropil1(i,:)] = calculateFNeuropil(temp_Y2, bw, radii, cellf1);%calculate neuropil
    F_cell_1(i,:) = cellf1(i,:) - 0.4*FNeuropil1(i,:);
end

cd ..
temp_Y2 = read_file(data_dirs{end-2});
cd(celldir);
cellf2 = NaN(length(expData),size(temp_Y2,3));
for i = 1:length(expData)% number of ROI
    load(expData(i).name); % load info from cell00x.mat
    %calculate cellf for the second part first
    for t=1:size(temp_Y2,3)% number of time frames in second half
        cellf2(i,t) = sum(temp_Y2(:,:,t).*double(bw),"all"); %Pre-20018b syntax for back-compatibility
    end
    cellf2(i,:) = 3+(cellf2(i,:)/sum(sum(bw)));
    [FNeuropil2(i,:)] = calculateFNeuropil(temp_Y2, bw, radii, cellf2);%calculate neuropil
    F_cell_2(i,:) = cellf2(i,:) - 0.4*FNeuropil2(i,:);
end

cd ..
tic;temp_Y2 = read_file(data_dirs{end-1});toc;
cd(celldir);
cellf3 = NaN(length(expData),size(temp_Y2,3));
for i = 1:length(expData)% number of ROI
    load(expData(i).name); % load info from cell00x.mat
    %calculate cellf for the second part first
    for t=1:size(temp_Y2,3)% number of time frames in second half
        cellf3(i,t) = sum(temp_Y2(:,:,t).*double(bw),"all"); %Pre-20018b syntax for back-compatibility
    end
    cellf3(i,:) = 3+(cellf3(i,:)/sum(sum(bw)));
    [FNeuropil3(i,:)] = calculateFNeuropil(temp_Y2, bw, radii, cellf3);%calculate neuropil
    F_cell_3(i,:) = cellf3(i,:) - 0.4*FNeuropil3(i,:);
end
% cd ..
% temp_Y2 = read_file(data_dirs{end-2});
% cd(celldir);
% cellf4 = NaN(length(expData),size(temp_Y2,3));
% for i = 1:length(expData)% number of ROI
%     load(expData(i).name); % load info from cell00x.mat
%     %calculate cellf for the second part first
%     for t=1:size(temp_Y2,3)% number of time frames in second half
%         cellf4(i,t) = sum(temp_Y2(:,:,t).*double(bw),"all"); %Pre-20018b syntax for back-compatibility
%     end
%     cellf4(i,:) = 3+(cellf4(i,:)/sum(sum(bw)));
%     [FNeuropil4(i,:)] = calculateFNeuropil(temp_Y2, bw, radii, cellf4);%calculate neuropil
%     F_cell_4(i,:) = cellf4(i,:) - 0.4*FNeuropil4(i,:);
% end
% 
% cd ..
% temp_Y2 = read_file(data_dirs{end});
% cd(celldir);
% cellf5 = NaN(length(expData),size(temp_Y2,3));
% for i = 1:length(expData)% number of ROI
%     load(expData(i).name); % load info from cell00x.mat
%     %calculate cellf for the second part first
%     for t=1:size(temp_Y2,3)% number of time frames in second half
%         cellf5(i,t) = sum(temp_Y2(:,:,t).*double(bw),"all"); %Pre-20018b syntax for back-compatibility
%     end
%     cellf5(i,:) = 3+(cellf5(i,:)/sum(sum(bw)));
%     [FNeuropil5(i,:)] = calculateFNeuropil(temp_Y2, bw, radii, cellf5);%calculate neuropil
%     F_cell_5(i,:) = cellf5(i,:) - 0.4*FNeuropil5(i,:);
% end

% cd ..
% temp_Y2 = read_file(data_dirs{end-1});
% cd(celldir);
% cellf6 = NaN(length(expData),size(temp_Y2,3));
% for i = 1:length(expData)% number of ROI
%     load(expData(i).name); % load info from cell00x.mat
%     %calculate cellf for the second part first
%     for t=1:size(temp_Y2,3)% number of time frames in second half
%         cellf6(i,t) = sum(temp_Y2(:,:,t).*double(bw),"all"); %Pre-20018b syntax for back-compatibility
%     end
%     cellf6(i,:) = 3+(cellf6(i,:)/sum(sum(bw)));
%     [FNeuropil6(i,:)] = calculateFNeuropil(temp_Y2, bw, radii, cellf6);%calculate neuropil
%     F_cell_6(i,:) = cellf6(i,:) - 0.4*FNeuropil6(i,:);
% end

tc_cellf = [F_cell_1 F_cell_2 F_cell_3];
tc_neuropil_sink = [FNeuropil1 FNeuropil2 FNeuropil3];
tc_cellf_0 = [cellf1 cellf2 cellf3];
save cellf.mat tc_neuropil_sink tc_cellf radii tc_cellf_0           

%% calculate dff (manually calculate, based on calc_dFFspon.m)
%dF/F = (F(t)-Fo)/Fo
stacks=dir('*r14*.tif');
imgFileID = stacks(2).name;
reader = ScanImageTiffReader(imgFileID);
descriptions = cellfun(@(s) assignments2StructOrObj(s), reader.descriptions());
frameRate = 1/(descriptions(3).frameTimestamps_sec - descriptions(2).frameTimestamps_sec);%~30 Hz
win = 2*60*frameRate;  %window duration = 2 minutes; 
rois = size(tc_cellf,1);

for i = 1:rois % the i-th cell
        
        disp(['Cell ' int2str(i) '/' int2str(rois)]);
        f0 = tc_cellf_0(i,:);
        f = tc_cellf(i,:);

        baseline = nan(size(f));
        for j = 1:length(f) % go through every time frame
            idx1 = max(1,round(j-win/2));
            idx2 = min(length(f),round(j+win/2));
            idxStep=max([1 round(0.25*frameRate)]); %use frames up to every 1/4 s
            baseline(j) = prctile(f(idx1:idxStep:idx2),10); %10th percentile of F(t)
        end
        cells.cellf{i} = f; %All column vectors
        cells.baseline{i} = baseline;
        cells.dFF{i} = (f-baseline)./(baseline);
        cells.dFF0{i} = (f0-baseline)./baseline;
        
%         cells.bw{i} = celldata.bw;
%         cells.isRedCell{i} = celldata.isRedCell;
end

   cells.t=(1./frameRate).*[0:numel(cells.cellf{1})-1]';
   save(fullfile(savematpath,'celldff.mat'),'cells');

%%
save cellf.mat tc_neuropil_sink tc_cellf radii tc_cellf_0   