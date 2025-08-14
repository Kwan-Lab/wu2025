% plot the bar graph: pswitch/reward difference between WT and KO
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
%% Plot ALT Behavior per Mouse _ WT
MP_Group=[];
Alt_Group=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\WT','MP_beh_cut.mat');
Altfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\WT','ALT_beh_cut.mat');
for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        MP_Group(i,:)=[WST,WSW,LST,LSW];
    end
    load(Altfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        Alt_Group(i,:)=[WST,WSW,LST,LSW];
    end
end
for i=1:length(Alt_Group)
    if sum(Alt_Group(i,:))==0 || sum(MP_Group(i,:))==0
        MP_Group(i,:)=NaN;
        Alt_Group(i,:)=NaN;
    end
end
c=[1,1,1,1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,4,4,4,4,4,4,4,5,5,5,5,5,5,6,6,6,7,8,8,8,8,9,10,10,11,12,12,12,12,12,12,13,13,13,13,13,14,15,15,15,15,15];

Alt_Group_Mean=sum(Alt_Group(:,[2,4]),2);
MP_Group_Mean=sum(MP_Group(:,[2,4]),2);
Alt_Group_Mean_Mouse=[];
MP_Group_Mean_Mouse=[];
for i=1:max(c)
    Alt_Group_Mean_Mouse(i)=nanmean(Alt_Group_Mean(c==i));
    MP_Group_Mean_Mouse( i)=nanmean(MP_Group_Mean(c==i));
end

Alt_minus_MP1 = MP_Group_Mean_Mouse-Alt_Group_Mean_Mouse;

%% Plot ALT Behavior per Mouse _ KO
MP_Group=[];
Alt_Group=[];
MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\KO','MP_beh_cut.mat');
Altfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\KO','ALT_beh_cut.mat');

for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        MP_Group(i,:)=[WST,WSW,LST,LSW];
    end
    load(Altfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
        Alt_Group(i,:)=[WST,WSW,LST,LSW];
    end
end
for i=1:length(Alt_Group)
    if sum(Alt_Group(i,:))==0 || sum(MP_Group(i,:))==0
        MP_Group(i,:)=NaN;
        Alt_Group(i,:)=NaN;
    end
end

c=[1,1,1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,3,4,4,4,5,5,5,5,5,5,6,6,7,7,7,7,7,8,8,8,8];

Alt_Group_Mean=sum(Alt_Group(:,[2,4]),2);
MP_Group_Mean=sum(MP_Group(:,[2,4]),2);

for i=1:max(c)
    Alt_KO_Group_Mean_Mouse(i)=nanmean(Alt_Group_Mean(c==i));
    MP_KO_Group_Mean_Mouse( i)=nanmean(MP_Group_Mean(c==i));
end

Alt_minus_MP2 = MP_KO_Group_Mean_Mouse-Alt_KO_Group_Mean_Mouse;
%% bar plot: SWITCH during predictive & ALT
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
b1 = bar(1,mean(Alt_Group_Mean_Mouse))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(Alt_Group_Mean_Mouse)),Alt_Group_Mean_Mouse,200,WT_color,'filled')
SEM1 = std(Alt_Group_Mean_Mouse)/sqrt(length(Alt_Group_Mean_Mouse));
errorbar(1,mean(Alt_Group_Mean_Mouse),SEM1,'_','Color','k','Capsize',50)

b2=bar(2,mean(Alt_KO_Group_Mean_Mouse))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(Alt_KO_Group_Mean_Mouse)),Alt_KO_Group_Mean_Mouse,200,KO_color,'filled')
SEM2 = std(Alt_KO_Group_Mean_Mouse)/sqrt(length(Alt_KO_Group_Mean_Mouse));
errorbar(2,mean(Alt_KO_Group_Mean_Mouse),SEM2,'_','Color','k','Capsize',50)
title('P(Swtich) Alternate')
ylabel('P(Swtich)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

%print('pSWITCH_bar_ALT','-depsc','-vector')

%% pswtich difference

figure
hold on
b1 = bar(1,mean(Alt_minus_MP1))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(Alt_minus_MP1)),Alt_minus_MP1,200,WT_color,'filled')
SEM1 = std(Alt_minus_MP1)/sqrt(length(Alt_minus_MP1));
errorbar(1,mean(Alt_minus_MP1),SEM1,'_','Color','k','CapSize',50)

b2 = bar(2,mean(Alt_minus_MP2))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(Alt_minus_MP2)),Alt_minus_MP2,200,KO_color,'filled')
SEM2 = std(Alt_minus_MP2)/sqrt(length(Alt_minus_MP2));
errorbar(2,mean(Alt_minus_MP2),SEM2,'_','Color','k','CapSize',50)
title('P(Switch) Predictive - P(Switch) Alternate')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
%ylim([-25 25])

ranksum(Alt_minus_MP1,Alt_minus_MP2)

%% sign test: compare the switch difference with 0
% Example data
observed_values = Alt_minus_MP2; 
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

%% Rewrd Rate Difference

MP_Reward=[];
Alt_Reward=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\WT','MP_beh_cut.mat');
Altfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\WT','ALT_beh_cut.mat');
for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        MP_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
    load(Altfilenames{i});
    if sessionData.nTrials>50
        Alt_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
end
for i=1:length(Alt_Reward)
    if sum(Alt_Reward(i,:))==0 || sum(MP_Reward(i,:))==0
        MP_Reward(i,:)=NaN;
        Alt_Reward(i,:)=NaN;
    end
end
c=[1,1,1,1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,4,4,4,4,4,4,4,5,5,5,5,5,5,6,6,6,7,8,8,8,8,9,10,10,11,12,12,12,12,12,12,13,13,13,13,13,14,15,15,15,15,15];

for i=1:max(c)
    Alt_Group_Reward_Mean_Mouse(i)=nanmean(Alt_Reward(c==i))*100;
    MP_Group_Reward_Mean_Mouse(i)=nanmean(MP_Reward(c==i))*100;
end

Alt_minus_MP1_Reward = MP_Group_Reward_Mean_Mouse-Alt_Group_Reward_Mean_Mouse;


%%
% Plot Alt Behavior SCN2a KO
MP_Reward=[];
Alt_Reward=[];
MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\KO','MP_beh_cut.mat');
Altfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_ALT\KO','ALT_beh_cut.mat');

for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        MP_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
    load(Altfilenames{i});
    if sessionData.nTrials>50
        Alt_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
end
for i=1:length(Alt_Reward)
    if sum(Alt_Reward(i,:))==0 || sum(MP_Reward(i,:))==0
        MP_Reward(i,:)=NaN;
        Alt_Reward(i,:)=NaN;
    end
end
c=[1,1,1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,3,4,4,4,5,5,5,5,5,5,6,6,7,7,7,7,7,8,8,8,8];
for i=1:max(c)
    Alt_Group_Reward_Mean_Mouse_KO(i)=nanmean(Alt_Reward(c==i))*100;
    MP_Group_Reward_Mean_Mouse_KO(i)=nanmean(MP_Reward(c==i))*100;
end

Alt_minus_MP2_Reward = MP_Group_Reward_Mean_Mouse_KO-Alt_Group_Reward_Mean_Mouse_KO;
%% bar plot: reward difference

figure
hold on
b1=bar(1,mean(Alt_minus_MP1_Reward));
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(Alt_minus_MP1_Reward)),Alt_minus_MP1_Reward,200,WT_color,'filled')
SEM1 = std(Alt_minus_MP1_Reward)/sqrt(length(Alt_minus_MP1_Reward));
errorbar(1,mean(Alt_minus_MP1_Reward),SEM1,'_','Color','k','CapSize',50)

b2 = bar(2,mean(Alt_minus_MP2_Reward));
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(Alt_minus_MP2_Reward)),Alt_minus_MP2_Reward,200,KO_color,'filled')
SEM2 = std(Alt_minus_MP2_Reward)/sqrt(length(Alt_minus_MP2_Reward));
errorbar(2,mean(Alt_minus_MP2_Reward),SEM2,'_','Color','k','CapSize',50)
title('P(Reward) Predictive - P(Reward) Alternate')
ylabel('P(Reward)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([-25 25])

ranksum(Alt_minus_MP1_Reward,Alt_minus_MP2_Reward)

%% bar plot: reward during predictive and ALT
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

% bar plot: reward during ALT
subplot(1,2,2)
hold on
b1 = bar(1,mean(Alt_Group_Reward_Mean_Mouse))
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(Alt_Group_Reward_Mean_Mouse)),Alt_Group_Reward_Mean_Mouse,200,WT_color,'filled')
SEM1 = std(Alt_Group_Reward_Mean_Mouse)/sqrt(length(Alt_Group_Reward_Mean_Mouse));
errorbar(1,mean(Alt_Group_Reward_Mean_Mouse),SEM1,'_','Color','k','Capsize',50)

b2=bar(2,mean(Alt_Group_Reward_Mean_Mouse_KO))
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(Alt_Group_Reward_Mean_Mouse_KO)),Alt_Group_Reward_Mean_Mouse_KO,200,KO_color,'filled')
SEM2 = std(Alt_Group_Reward_Mean_Mouse_KO)/sqrt(length(Alt_Group_Reward_Mean_Mouse_KO));
errorbar(2,mean(Alt_Group_Reward_Mean_Mouse_KO),SEM2,'_','Color','k','Capsize',50)
title('P(Reward) Alternate')
ylabel('P(Reward)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

ranksum(Alt_Group_Reward_Mean_Mouse,Alt_Group_Reward_Mean_Mouse_KO)

print('preward_bar_ALT','-depsc','-vector')