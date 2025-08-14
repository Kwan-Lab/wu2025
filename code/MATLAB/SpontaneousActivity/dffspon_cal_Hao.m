%% After cellROI, compute dF/F of spontaneous activity 


clearvars;
%close all;

tic;    %set clock to estimate how long this takes

%% Set path

dirs = ['X:\HaoWu\PT neurons\20230629 898\898_cell4_zoom4_pwr35_z1_z12_z22_10min_20230630' ...
    '\ROI_total_substack3.tif'];
cd(['X:\HaoWu\PT neurons\20230629 898\898_cell4_zoom4_pwr35_z1_z12_z22_10min_20230630' ...
    '\ROI_total_substack3.tif']);
expData = dir('*cell0*')

%% process data files
for i = 1:numel(expData)
    %% setup/create subdirectories to save analysis and figures
    disp(['Processing file ' int2str(i) ' out of ' int2str(numel(expData)) '.']);
    
%    stackInfo = load('stackinfo.mat');
    stackInfo.frameRate = 7.86; 

    % calculate the dF/F
    neuropilSubtractFactor = 0;  %neuropil subtraction
    
    [ cells ] = calc_dFFspon( stackInfo, neuropilSubtractFactor );
    
    if isfield(cells,'bw')
        for k = 1:numel(cells.bw)
            temp=regionprops(cells.bw{k},'centroid');
            cells.centroid{k} = temp.Centroid;
        end
    end
    
    for i =1:length(cells.dFF)
        cells.norm_dFF{1,i} = cells.dFF{1,i}./prctile(cells.dFF{1,i},100);
    end
        
    %save the dF/F so don't have to re-compute every time
    save(fullfile(dirs,'dff.mat'),...
        'cells');
    
%     clearvars -except i dirs expData;F
end


%% Plot dF/F of all the cells
if ~isfield(cells,'dFF')
    cells.dFF = [];
    cells.t = NaN;
end

% figure;
hF = figure();
hA = axes(hF);
t = tiledlayout(length(cells.dFF),1);
t.TileSpacing = 'compact';
t.Padding = 'compact';
box off;


for i = 1:length(cells.dFF)
    nexttile;
    plot(cells.t, cells.dFF{i}*100);
  %  ylim([-0.05 0.2]);
    xlim([0 1800]);

    if i ~= length(cells.dFF)
        set(gca,'XTick',[]);
        
    else
        xlabel('Time(s)');
        ylabel('dF/F');
    end
    
end

for i = 1:length(cells.cellf)
    avg_f(i) = mean(cells.cellf{i});
end

%% organize all dff from different substacks (dff --> alldff)
% one neuron is one subunit: consist of 3 substacks
%make a allRawdFF cell array%4 X 1

% before peeling, should normalize the dFF, since deeper substack dff is
% lower
stackInfo.frameRate = 7.86; %frame rate is the only metric used for analyzing spontaneous activity, so no need to load the entire stackinfo.mat
cd ..
frameRate = stackInfo.frameRate;
expFolder = dir('*ROI_*');
for i = 1:numel(expFolder)
    tempDir =  strcat(expFolder(i).name,'\');
    cd(tempDir);
    load dff.mat;
    allRawdFF{i,1} = cells.dFF;
    allNormdFF{i,1} = cells.norm_dFF;%origin cells.dFF
    cd ..
end

save alldff.mat allRawdFF allNormdFF% this is for all substacks of one neuron


%% OASIS: devonvolution of calcium spikes
%load alldff.mat
oasis_setup;
frameRate = 7.86;
c = {};% c is denoised trace
s = {};% s is deconvolved signal
tc = [];
for i = 1:length(allRawdFF)% number of substack
    for j = 1:length(allRawdFF{i,1}) % number of the ROI in this substack
        if i == 1 % set another set of parameters for substack1
            [c{i,1}{1,j}, s{i,1}{1,j}, options] = deconvolveCa(allRawdFF{i,1}{1,j}, 'foopsi', 'ar1', ...
                'smin', -3, 'optimize_pars', true, 'optimize_b', true);
        elseif i == 2 % set another set of parameters for substack1
            [c{i,1}{1,j}, s{i,1}{1,j}, options] = deconvolveCa(allRawdFF{i,1}{1,j}, 'foopsi', 'ar1', ...
                'smin', -4,'optimize_pars', true, 'optimize_b', true);
        elseif i == 3
            [c{i,1}{1,j}, s{i,1}{1,j}, options] = deconvolveCa(allRawdFF{i,1}{1,j}, 'foopsi','ar1', ...
                'optimize_pars',true,'optimize_b', true,'smin',-4);
        %figure;hist(s{i,1}{1,j}(s{i,1}{1,j}>0),20);
        end
        s_norm{i,1}{1,j} = s{i,1}{1,j}./median(s{i,1}{1,j}(s{i,1}{1,j}>0));%normalize s for each trace, use median
        %save the time constant
        tc(i,j) = options.pars;
    end
end

 save oasis_spike.mat s_norm tc

% Analyze inferred spike rate

for i =1:length(s_norm)
    for j = 1:length(s_norm{i,1})
        CalciumEventRate(i,j) = sum(s_norm{i,1}{1,j})./(14250./frameRate);
        s_index{i,1}{1,j} = s_norm{i,1}{1,j} > 0;
        CalciumFrequency(i,j) = sum(s_index{i,1}{1,j})./(14250./frameRate);
    end
end
 %save oasis_ER_freq.mat CalciumEventRate CalciumFrequency
figure;fig = subplot(3,1,1);plot(allRawdFF{1,1}{1,1});hold on;plot(s{1,1}{1,1});
hold on;subplot(3,1,2);plot(allRawdFF{2,1}{1,1});hold on;plot(s{2,1}{1,1});
subplot(3,1,3);plot(allRawdFF{3,1}{1,1});hold on; plot(s{3,1}{1,1});
%saveas(fig,'oasis_allsubstack');

%% calculate the correlation of spikes (after peeling/OASIS)
load oasis_spike.mat

% turn Outputspike into a big matrix
spike_m = [];
for i = 1:3
    for j = 1:length(s_norm{i,1})
        spike_m(end+1,:) = s_norm{i,1}{1,j};
    end
end

%calculate the correlation between spike_m
corr_spike = corr(spike_m');

% calculate the correlation between different substacks
n_ROI_1 = length(s_norm{1,1});
n_ROI_2 = length(s_norm{2,1});
n_ROI_3 = length(s_norm{3,1});

if n_ROI_1 > 1
    temp = corr_spike(1,1:n_ROI_1);
    tempt = temp.';
    m = (1:size(tempt,1)).'> (1:size(tempt,2));
    corr_1_1_spk = tempt(m)
    clear temp tempt m
end
if n_ROI_2 > 1
    temp = corr_spike(n_ROI_1+1:n_ROI_1+n_ROI_2,n_ROI_1+1:n_ROI_1+n_ROI_2);
    tempt = temp.';
    m = (1:size(tempt,1)).'> (1:size(tempt,2));
    corr_2_2_spk = tempt(m)
    clear temp tempt m
end
if n_ROI_3 > 1
    temp = corr_spike(n_ROI_1+n_ROI_2+1:end,n_ROI_1+n_ROI_2+1:end);
    tempt = temp.';
    m = (1:size(tempt,1)).'> (1:size(tempt,2));
    corr_3_3_spk = tempt(m)
    clear temp tempt m
end
corr_1_2_spk = corr_spike(n_ROI_1+1:n_ROI_1+n_ROI_2,1:n_ROI_1);
corr_1_3_spk = corr_spike(n_ROI_1+n_ROI_2+1:end,1:n_ROI_1);
% if n_ROI_1 > 1
%     corr_1_2_spk = reshape(corr_1_2_spk0, [length(corr_1_2_spk0)+height(corr_1_2_spk0) 1])
%     corr_1_3_spk = reshape(corr_1_3_spk0, [length(corr_1_3_spk0)+height(corr_1_3_spk0) 1])
% else 
%     corr_1_2_spk = corr_1_2_spk0'
%     corr_1_3_spk = corr_1_3_spk0'
% end
corr_2_3_spk = corr_spike(n_ROI_1+n_ROI_2+1:end,n_ROI_1+1:n_ROI_1+n_ROI_2);
if length(corr_2_3_spk) > height(corr_2_3_spk)
    corr_2_3_spk = corr_2_3_spk';
end
% if n_ROI_2 > 1
%     corr_2_3_spk = reshape(corr_2_3_spk0, [length(corr_2_3_spk0)+height(corr_2_3_spk0) 1])
% else
%     corr_2_3_spk = corr_2_3_spk0'
% end


% plot the correlation as a heatmap
% h_corrspike = heatmap(corr_spike,'CellLabelColor','none','GridVisible','off','ColorLimits',[0.7 1]);
% h_corrspike.Colormap = [1 1 0;1 0.75 0; 1 0.5 0; 1 0.25 0;1 0 0];

save corr.mat corr_spike corr_1_2_spk corr_1_3_spk corr_2_3_spk;

%% calculate the conditional probability (after OASIS)
spike_y = spike_m > 0;% turn the spike matrix into yes or no
tw = 3; %time window = 3 (1s) or 7 (2s)
spk1 = sum(spike_y(1:n_ROI_1,:),2);
spk2 = sum(spike_y(n_ROI_1+1:n_ROI_1+n_ROI_2,:),2);
spk3 = sum(spike_y(n_ROI_1+n_ROI_2+1:end,:),2);
%time/frame of the spike
spk1_2 = zeros(n_ROI_2,n_ROI_1);
spk1_3 = zeros(n_ROI_3,n_ROI_1);
spk2_3 = zeros(n_ROI_3,n_ROI_2);
spk2_1 = zeros(n_ROI_1,n_ROI_2);
spk3_1 = zeros(n_ROI_1,n_ROI_3);
spk3_2 = zeros(n_ROI_2,n_ROI_3);

for t = 1:14250
    for s = 1:n_ROI_1
        if spike_y(s,t) == 1% if there is a spike in soma/proximal trunk
            for n = 1:n_ROI_2 % for every roi in trunk/substack 2
                if sum(spike_y(n_ROI_1+n,max(1,t-tw):min(14247,t+tw))) > 0
                    spk1_2(n,s) = spk1_2(n,s) + 1;
                end
            end
            for n = 1:n_ROI_3 % for every roi in tufts/substack3
                if sum(spike_y(n_ROI_1+n_ROI_2+n,max(1,t-tw):min(14247,t+tw)),2) > 0
                    spk1_3(n,s) = spk1_3(n,s) + 1;
                end
            end
        end
    end

    for s = 1:n_ROI_2
        if spike_y(n_ROI_1+s,t) == 1% if there is a spike in trunk
            for n = 1:n_ROI_1 % for every roi in soma
                if sum(spike_y(n,max(1,t-tw):min(14247,t+tw)),2) > 0
                    spk2_1(n,s) = spk2_1(n,s) + 1;
                end
            end
            for n = 1:n_ROI_3 % for every roi in tufts/substack3
                if sum(spike_y(n_ROI_1+n_ROI_2+n,max(1,t-tw):min(14247,t+tw)),2) > 0
                    spk2_3(n,s) = spk2_3(n,s) + 1;
                end
            end
        end
    end

    for s = 1:n_ROI_3
        if spike_y(n_ROI_1+n_ROI_2+s,t) == 1% if there is a spike in tufts
            for n = 1:n_ROI_1 % for every roi in soma
                if sum(spike_y(n,max(1,t-tw):min(14247,t+tw)),2) > 0
                    spk3_1(n,s) = spk3_1(n,s) + 1;
                end
            end
            for n = 1:n_ROI_2 % for every roi in trunk
                if sum(spike_y(n_ROI_1+n,max(1,t-tw):min(14247,t+tw)),2) > 0
                    spk3_2(n,s) = spk3_2(n,s) + 1;
                end
            end
        end
    end
end
prob_1_2 = spk1_2./spk1';
prob_1_3 = spk1_3./spk1';
prob_2_1 = spk2_1./spk2';
if length(prob_2_1) > height(prob_2_1)
    prob_2_1 = prob_2_1';
end
prob_2_3 = spk2_3./spk2';
prob_3_1 = (spk3_1./spk3')';
prob_3_2 = (spk3_2./spk3')';


save cond_prob_1s.mat prob_1_2 prob_1_3 prob_2_1 prob_2_3 prob_3_1 prob_3_2
