% plot the bar graph: pswitch/reward difference between WT and KO
%% set up figure
clear
set(groot, ...
    'DefaultFigureColor', 'w', ...
    'DefaultAxesLineWidth', 2, ...
    'DefaultAxesXColor', 'k', ...
    'DefaultAxesYColor', 'k', ...
    'DefaultAxesFontUnits', 'points', ...
    'DefaultAxesFontSize', 20, ... 
    'DefaultAxesFontName', 'Helvetica', ...
    'DefaultLineLineWidth', 1, ...
    'DefaultTextFontUnits', 'Points', ...
    'DefaultTextFontSize', 20, ... 
    'DefaultTextFontName', 'Helvetica', ...
    'DefaultAxesBox', 'off', ...
    'DefaultLineLineWidth',3);

% set the tickdirs to go out - need to run these lines in this specific order
set(groot, 'DefaultAxesTickDir', 'out');
set(groot, 'DefaultAxesTickDirMode', 'manual');
set(0,'defaultfigureposition',[40 40 1200 800]);

% colormap
% add current path with underlying folders
addpath(genpath(pwd));

colors=cbrewer('seq','YlOrRd',256);
%% Plot WSLS Behavior per Mouse _ WT
MP_Group=[];
WSLS_Group=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
MPfilenames=extractFileNamesWithEnding('G:\logfile_imaging\WT','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile_imaging\WT','WSLS_beh_cut.mat');
for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        MP_Group(i,:)=[WST,WSW,LST,LSW];
    end
    load(WSLSfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        WSLS_Group(i,:)=[WST,WSW,LST,LSW];
    end
end
for i=1:length(WSLS_Group)
    if sum(WSLS_Group(i,:))==0 || sum(MP_Group(i,:))==0
        MP_Group(i,:)=NaN;
        WSLS_Group(i,:)=NaN;
    end
end


%c=[1,1,1,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,4,4,4,4,5,5,5,5,5,5,6,7,8,8,8,8,8,9,9,9,9,9,10,10,10,10,11,11,11,11,11,11,11,11,12,12,13,14,15,16,15,16,15,16,10,17,18,18,19,19,20,20,21,21,21,21,22,22,22,22,22,23,24,24,24,24,24,24,25,25,26,26,27,27,27,27,30,30,30,30,30,30,31,31,31,31,32,32,32,33,33,34,34,34,35,35,35,36,36,36,37,37,37,38,38,38,28,28,29,29,14];
c=[1 1	1	1	1	2	2	2	2	2	3	3	3	3	4	4	4	4	4	4	4	4	5	5];


WSLS_Group_Mean=sum(WSLS_Group(:,[2,4]),2);
MP_Group_Mean=sum(MP_Group(:,[2,4]),2);
WSLS_Group_Mean_Mouse=[];
MP_Group_Mean_Mouse=[];
for i=1:max(c)
    WSLS_Group_Mean_Mouse(i)=nanmean(WSLS_Group_Mean(c==i));
    MP_Group_Mean_Mouse(i)=nanmean(MP_Group_Mean(c==i));
end

WSLS_minus_MP1 = MP_Group_Mean_Mouse-WSLS_Group_Mean_Mouse;

%% Plot WSLS Behavior per Mouse _ KO
MP_Group=[];
WSLS_Group=[];
MPfilenames=extractFileNamesWithEnding('G:\logfile_imaging\KO','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile_imaging\KO','WSLS_beh_cut.mat');
for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        MP_KO_Group(i,:)=[WST,WSW,LST,LSW];
    end
    load(WSLSfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        WSLS_KO_Group(i,:)=[WST,WSW,LST,LSW];
    end
end
for i=1:length(WSLS_KO_Group)
    if sum(WSLS_KO_Group(i,:))==0 || sum(MP_KO_Group(i,:))==0
        MP_KO_Group(i,:)=NaN;
        WSLS_KO_Group(i,:)=NaN;
    end
end

%c=[1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,5,5,5,5,6,6,6,6,6,7,7,7,7,7,8,8,8,8,8,9,9,10,10,10,10,10,11,11,11,11,12,12,12,12,12,13,13,13,13,13,14,14,14,14,14,15,15,15,15,15,15,15,16,16,16,16,16,17,17,17,17,17,18,18,18,18,18,9,19,19,20,20,20,20,21,22,22,23,23,23,24,24,25,25,25,25,25,25];
c=[1 1	1	1	2	2	2	2	2	3	3	3	3	3	4	4	4	4	4	5	5	5	5	6	6	6	6	6	7	7	7	7	7	8	8	8	8	8	9	9	9	9	9	9	9	10	10	10	10	10	11	11	11	11	11];


WSLS_KO_Group_Mean=sum(WSLS_KO_Group(:,[2,4]),2);
MP_KO_Group_Mean=sum(MP_KO_Group(:,[2,4]),2);
WSLS_KO_Group_Mean_Mouse=[];
MP_KO_Group_Mean_Mouse=[];
for i=1:max(c)
    WSLS_KO_Group_Mean_Mouse(i)=nanmean(WSLS_KO_Group_Mean(c==i));
    MP_KO_Group_Mean_Mouse( i)=nanmean(MP_KO_Group_Mean(c==i));
end

WSLS_minus_MP2 = MP_KO_Group_Mean_Mouse-WSLS_KO_Group_Mean_Mouse;
%% bar plot: SWITCH during predictive & wsls
figure;subplot(1,2,1);
hold on
b1 = bar(1,mean(MP_Group_Mean_Mouse))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(MP_Group_Mean_Mouse)),MP_Group_Mean_Mouse,200,WT_color,'filled')
SEM1 = std(MP_Group_Mean_Mouse)/sqrt(length(MP_Group_Mean_Mouse));
errorbar(1,mean(MP_Group_Mean_Mouse),SEM1,'_','Color','k','Capsize',50)

b2=bar(2,mean(MP_KO_Group_Mean_Mouse))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(MP_KO_Group_Mean_Mouse)),MP_KO_Group_Mean_Mouse,200,KO_color,'filled')
SEM2 = std(MP_KO_Group_Mean_Mouse)/sqrt(length(MP_KO_Group_Mean_Mouse));
errorbar(2,mean(MP_KO_Group_Mean_Mouse),SEM2,'_','Color','k','Capsize',50)
title('P(Swtich) Predictive')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

% bar plot: switch during WSLS
subplot(1,2,2)
hold on
b1 = bar(1,mean(WSLS_Group_Mean_Mouse))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(WSLS_Group_Mean_Mouse)),WSLS_Group_Mean_Mouse,200,WT_color,'filled')
SEM1 = std(WSLS_Group_Mean_Mouse)/sqrt(length(WSLS_Group_Mean_Mouse));
errorbar(1,mean(WSLS_Group_Mean_Mouse),SEM1,'_','Color','k','Capsize',50)

b2=bar(2,mean(WSLS_KO_Group_Mean_Mouse))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(WSLS_KO_Group_Mean_Mouse)),WSLS_KO_Group_Mean_Mouse,200,KO_color,'filled')
SEM2 = std(WSLS_KO_Group_Mean_Mouse)/sqrt(length(WSLS_KO_Group_Mean_Mouse));
errorbar(2,mean(WSLS_KO_Group_Mean_Mouse),SEM2,'_','Color','k','Capsize',50)
title('P(Swtich) WSLS')
ylabel('P(Swtich)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

print('pSWITCH_bar_WSLS_img_only','-depsc','-vector')

ranksum(WSLS_Group_Mean_Mouse,WSLS_KO_Group_Mean_Mouse)
%% bar graph: switch difference

figure
hold on
b1=bar(1,mean(WSLS_minus_MP1));
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(WSLS_minus_MP1)),WSLS_minus_MP1,200,WT_color,'filled')
SEM1 = std(WSLS_minus_MP1)/sqrt(length(WSLS_minus_MP1));
errorbar(1,mean(WSLS_minus_MP1),SEM1,'_','Color','k','CapSize',80)

b2=bar(2,mean(WSLS_minus_MP2));
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(WSLS_minus_MP2)),WSLS_minus_MP2,200,KO_color,'filled')
SEM2 = std(WSLS_minus_MP2)/sqrt(length(WSLS_minus_MP2));
errorbar(2,mean(WSLS_minus_MP2),SEM2,'_','Color','k','CapSize',80)
title('P(Switch) Predictive - P(Switch) WSLS')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([-25 25])
print('pSWITCH_bar_WSLS_diff_img_only','-depsc','-vector')
ranksum(WSLS_minus_MP1,WSLS_minus_MP2)

%% sign test: compare the switch difference with 0
% Example data
observed_values = WSLS_minus_MP2;  % Your data
hypothesized_median = 0;  % The median you are testing against

% Step 1: Compute differences
differences = observed_values - hypothesized_median;

% Step 2: Count positive and negative differences
positive_differences = sum(differences > 0);
negative_differences = sum(differences < 0);
zero_differences = sum(differences == 0);

% Step 3: Perform the sign test
% The number of non-zero differences
n = positive_differences + negative_differences;

% The number of positive or negative differences (whichever is smaller)
test_statistic = min(positive_differences, negative_differences);

% Use the binomial distribution to calculate the p-value
% The null hypothesis is that the number of positive and negative signs are equal.
p_value = 2 * binocdf(test_statistic, n, 0.5);

% Display results
fprintf('Positive differences: %d\n', positive_differences);
fprintf('Negative differences: %d\n', negative_differences);
fprintf('Zero differences: %d\n', zero_differences);
fprintf('Test statistic: %d\n', test_statistic);
fprintf('p-value: %.4f\n', p_value);

% Conclusion
if p_value < 0.05
    fprintf('Reject the null hypothesis: There is significant evidence to suggest that the median differs from %.2f.\n', hypothesized_median);
else
    fprintf('Fail to reject the null hypothesis: There is no significant evidence to suggest that the median differs from %.2f.\n', hypothesized_median);
end

%% Same plot as above but for reward rate

% Plot WSLS Behavior WT
MP_Reward=[];
WSLS_Reward=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
MPfilenames=extractFileNamesWithEnding('G:\logfile_imaging\WT','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile_imaging\WT','WSLS_beh_cut.mat');
for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        MP_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
    load(WSLSfilenames{i});
    if sessionData.nTrials>50
        WSLS_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
end
for i=1:length(WSLS_Reward)
    if sum(WSLS_Reward(i,:))==0 || sum(MP_Reward(i,:))==0
        MP_Reward(i,:)=NaN;
        WSLS_Reward(i,:)=NaN;
    end
end
c=[1 1	1	1	1	2	2	2	2	2	3	3	3	3	4	4	4	4	4	4	4	4	5	5];
for i=1:max(c)
    WSLS_Group_Reward_Mean_Mouse(i)=nanmean(WSLS_Reward(c==i))*100;
    MP_Group_Reward_Mean_Mouse(i)=nanmean(MP_Reward(c==i))*100;
end

WSLS_minus_MP1_Rewardrate = MP_Group_Reward_Mean_Mouse-WSLS_Group_Reward_Mean_Mouse;


%%
% Plot WSLS Behavior KO Mice
MP_Reward=[];
WSLS_Reward=[];
MPfilenames=extractFileNamesWithEnding('G:\logfile_imaging\KO','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile_imaging\KO','WSLS_beh_cut.mat');
for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        MP_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
    load(WSLSfilenames{i});
    if sessionData.nTrials>50
        WSLS_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
end
for i=1:length(WSLS_Reward)
    if sum(WSLS_Reward(i,:))==0 || sum(MP_Reward(i,:))==0
        MP_Reward(i,:)=NaN;
        WSLS_Reward(i,:)=NaN;
    end
end

%c=[1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,5,5,5,5,6,6,6,6,6,7,7,7,7,7,8,8,8,8,8,9,9,10,10,10,10,10,11,11,11,11,12,12,12,12,12,13,13,13,13,13,14,14,14,14,14,15,15,15,15,15,15,15,16,16,16,16,16,17,17,17,17,17,18,18,18,18,18,9,19,19,20,20,20,20,21,22,22,23,23,23,24,24,25,25,25,25,25,25];
c=[1 1	1	1	2	2	2	2	2	3	3	3	3	3	4	4	4	4	4	5	5	5	5	6	6	6	6	6	7	7	7	7	7	8	8	8	8	8	9	9	9	9	9	9	9	10	10	10	10	10	11	11	11	11	11];

for i=1:max(c)
    WSLS_Group_Reward_Mean_Mouse_KO(i)=nanmean(WSLS_Reward(c==i))*100;
    MP_Group_Reward_Mean_Mouse_KO(i)=nanmean(MP_Reward(c==i))*100;
end

WSLS_minus_MP2_Rewardrate = MP_Group_Reward_Mean_Mouse_KO-WSLS_Group_Reward_Mean_Mouse_KO;
%% bar plot: reward during predictive & wsls
figure;subplot(1,2,1);
hold on
b1 = bar(1,mean(MP_Group_Reward_Mean_Mouse))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(MP_Group_Reward_Mean_Mouse)),MP_Group_Reward_Mean_Mouse,200,WT_color,'filled')
SEM1 = std(MP_Group_Reward_Mean_Mouse)/sqrt(length(MP_Group_Reward_Mean_Mouse));
errorbar(1,mean(MP_Group_Reward_Mean_Mouse),SEM1,'_','Color','k','Capsize',50)

b2=bar(2,mean(MP_Group_Reward_Mean_Mouse_KO))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(MP_Group_Reward_Mean_Mouse_KO)),MP_Group_Reward_Mean_Mouse_KO,200,KO_color,'filled')
SEM2 = std(MP_Group_Reward_Mean_Mouse_KO)/sqrt(length(MP_Group_Reward_Mean_Mouse_KO));
errorbar(2,mean(MP_Group_Reward_Mean_Mouse_KO),SEM2,'_','Color','k','Capsize',50)
title('P(Reward) Predictive')
ylabel('P(Reward)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

ranksum(MP_Group_Reward_Mean_Mouse,MP_Group_Reward_Mean_Mouse_KO)

% bar plot: reward during WSLS
subplot(1,2,2)
hold on
b1 = bar(1,mean(WSLS_Group_Reward_Mean_Mouse))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(WSLS_Group_Reward_Mean_Mouse)),WSLS_Group_Reward_Mean_Mouse,200,WT_color,'filled')
SEM1 = std(WSLS_Group_Reward_Mean_Mouse)/sqrt(length(WSLS_Group_Reward_Mean_Mouse));
errorbar(1,mean(WSLS_Group_Reward_Mean_Mouse),SEM1,'_','Color','k','Capsize',50)

b2=bar(2,mean(WSLS_Group_Reward_Mean_Mouse_KO))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(WSLS_Group_Reward_Mean_Mouse_KO)),WSLS_Group_Reward_Mean_Mouse_KO,200,KO_color,'filled')
SEM2 = std(WSLS_Group_Reward_Mean_Mouse_KO)/sqrt(length(WSLS_Group_Reward_Mean_Mouse_KO));
errorbar(2,mean(WSLS_Group_Reward_Mean_Mouse_KO),SEM2,'_','Color','k','Capsize',50)
title('P(Reward) WSLS')
ylabel('P(Reward)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

ranksum(WSLS_Group_Reward_Mean_Mouse,WSLS_Group_Reward_Mean_Mouse_KO)

%print('reward_bar_WSLS_img_only','-depsc','-vector')

%% bar plot: reward difference between WSLS and predictive
figure
hold on
b1 = bar(1,mean(WSLS_minus_MP1_Rewardrate))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(WSLS_minus_MP1_Rewardrate)),WSLS_minus_MP1_Rewardrate,200,WT_color,'filled')
SEM1 = std(WSLS_minus_MP1_Rewardrate)/sqrt(length(WSLS_minus_MP1_Rewardrate));
errorbar(1,mean(WSLS_minus_MP1_Rewardrate),SEM1,'_','Color','k','Capsize',50)

b2=bar(2,mean(WSLS_minus_MP2_Rewardrate))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(WSLS_minus_MP2_Rewardrate)),WSLS_minus_MP2_Rewardrate,200,KO_color,'filled')
SEM2 = std(WSLS_minus_MP2_Rewardrate)/sqrt(length(WSLS_minus_MP2_Rewardrate));
errorbar(2,mean(WSLS_minus_MP2_Rewardrate),SEM2,'_','Color','k','Capsize',50)
title('P(Reward) Predictive - P(Reward) WSLS')
ylabel('P(Reward)')
xticks([1 2])
xticklabels({'Scn2a+/-','Scn2a+/-'})
xlim([0,3])

ranksum(WSLS_minus_MP1_Rewardrate,WSLS_minus_MP2_Rewardrate)
print('reward_bar_WSLS_diff_img_only','-depsc','-vector')