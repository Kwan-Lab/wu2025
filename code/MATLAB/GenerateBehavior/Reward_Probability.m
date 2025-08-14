% Code used to generate Scatterplot comparing Reward Rates between blocks 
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
%% WT reward: Predictive v.s. WSLS
MP_Reward=[];
WSLS_Reward=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
% Include File Locations Here

MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\WT','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\WT','WSLS_beh_cut.mat');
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

c=[1,1,1,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,4,4,4,4,5,5,5,5,5,5,6,7,8,8,8,8,8,9,9,9,9,9,10,10,10,10,11,11,11,11,11,11,11,11,12,12,13,14,15,16,15,16,15,16,10,17,18,18,19,19,20,20,21,21,21,21,22,22,22,22,22,23,24,24,24,24,24,24,25,25,26,26,27,27,27,27,30,30,30,30,30,30,31,31,31,31,32,32,32,33,33,34,34,34,35,35,35,36,36,36,37,37,37,38,38,38,28,28,29,29,14];
for i=1:max(c)
    WSLS_Group_Reward_Mean_Mouse(i)=nanmean(WSLS_Reward(c==i));
    MP_Group_Reward_Mean_Mouse(i)=nanmean(MP_Reward(c==i));
end
mean_WSLS = mean(WSLS_Group_Reward_Mean_Mouse)*100;
mean_MP = mean(MP_Group_Reward_Mean_Mouse)*100;
SEM_WSLS = (std(WSLS_Group_Reward_Mean_Mouse)/sqrt(length(WSLS_Group_Reward_Mean_Mouse)))*100;
SEM_MP = (std(MP_Group_Reward_Mean_Mouse)/sqrt(length(MP_Group_Reward_Mean_Mouse)))*100;

%% scatter plot
figure;
hold on
title('P(Reward) during Predictive vs. WSLS')
scatter(WSLS_Group_Reward_Mean_Mouse*100,MP_Group_Reward_Mean_Mouse*100,200,WT_color,'filled');
plot([mean_WSLS-SEM_WSLS mean_WSLS+SEM_WSLS],[mean_MP mean_MP],'r')
plot([mean_WSLS mean_WSLS],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Reward) WSLS')   
ylabel('P(Reward) Predictive')
xlim([0,80])
xticks(0:10:80)
ylim([0,80])
line([0 80],[0 80],'Color','k')
axis square

%% KO reward: Predictive v.s. WSLS
MP_Reward=[];
WSLS_Reward=[];
% Include File Locations Here

MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\KO','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\KO','WSLS_beh_cut.mat');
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

c=[1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,5,5,5,5,6,6,6,6,6,7,7,7,7,7,8,8,8,8,8,9,9,10,10,10,10,10,11,11,11,11,12,12,12,12,12,13,13,13,13,13,14,14,14,14,14,15,15,15,15,15,15,15,16,16,16,16,16,17,17,17,17,17,18,18,18,18,18,9,19,19,20,20,20,20,21,22,22,23,23,23,24,24,25,25,25,25,25,25];
for i=1:max(c)
    WSLS_Group_Reward_Mean_Mouse_KO(i)=nanmean(WSLS_Reward(c==i));
    MP_Group_Reward_Mean_Mouse_KO(i)=nanmean(MP_Reward(c==i));
end
mean_WSLS = mean(WSLS_Group_Reward_Mean_Mouse_KO)*100;
mean_MP = mean(MP_Group_Reward_Mean_Mouse_KO)*100;
SEM_WSLS = (std(WSLS_Group_Reward_Mean_Mouse_KO)/sqrt(length(WSLS_Group_Reward_Mean_Mouse_KO)))*100;
SEM_MP = (std(MP_Group_Reward_Mean_Mouse_KO)/sqrt(length(MP_Group_Reward_Mean_Mouse_KO)))*100;

figure;
hold on
title('P(Reward) during Predictive vs. WSLS')
scatter(WSLS_Group_Reward_Mean_Mouse_KO*100,MP_Group_Reward_Mean_Mouse_KO*100,200,KO_color,'filled');
plot([mean_WSLS-SEM_WSLS mean_WSLS+SEM_WSLS],[mean_MP mean_MP],'r')
plot([mean_WSLS mean_WSLS],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Reward) WSLS')   
ylabel('P(Reward) Predictive')
xlim([0,80])
xticks(0:10:80)
ylim([0,80])
line([0 80],[0 80],'Color','k')
axis square

%% WT reward: Predictive v.s. ALT

MP_Reward=[];
Alt_Reward=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
% Include File Locations Here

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
    Alt_Group_Reward_Mean_Mouse(i)=nanmean(Alt_Reward(c==i));
    MP_Group_Reward_Mean_Mouse(i)=nanmean(MP_Reward(c==i));
end
mean_ALT = 100*mean(Alt_Group_Reward_Mean_Mouse);
mean_MP = 100*mean(MP_Group_Reward_Mean_Mouse);
SEM_ALT = 100*(std(Alt_Group_Reward_Mean_Mouse)/sqrt(length(Alt_Group_Reward_Mean_Mouse)));
SEM_MP = 100*(std(MP_Group_Reward_Mean_Mouse)/sqrt(length(MP_Group_Reward_Mean_Mouse)));
f2=figure;
hold on
title('P(Reward) during Predictive vs. Alternate')
scatter(Alt_Group_Reward_Mean_Mouse*100,MP_Group_Reward_Mean_Mouse*100,200,WT_color,'filled');
plot([mean_ALT-SEM_ALT mean_ALT+SEM_ALT],[mean_MP mean_MP],'r')
plot([mean_ALT mean_ALT],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Reward) Alternate')   
ylabel('P(Reward) Predictive')
xlim([0,80])
xticks(0:10:80)
ylim([0,80])
line([0 80],[0 80],'Color','k')
axis square


%% KO reward: Predictive v.s. ALT
MP_Reward=[];
Alt_Reward=[];
% Include File Locations Here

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

for i=1:8
    Alt_Group_Reward_Mean_Mouse_KO(i)=nanmean(Alt_Reward(c==i));
    MP_Group_Reward_Mean_Mouse_KO(i)=nanmean(MP_Reward(c==i));
end
mean_ALT = 100*mean(Alt_Group_Reward_Mean_Mouse_KO);
mean_MP = 100*mean(MP_Group_Reward_Mean_Mouse_KO);
SEM_ALT = 100*(std(Alt_Group_Reward_Mean_Mouse_KO)/sqrt(length(Alt_Group_Reward_Mean_Mouse_KO)));
SEM_MP = 100*(std(MP_Group_Reward_Mean_Mouse_KO)/sqrt(length(MP_Group_Reward_Mean_Mouse_KO)));
f2=figure;
hold on
title('P(Reward) during Predictive vs. Alternate')
scatter(Alt_Group_Reward_Mean_Mouse_KO*100,MP_Group_Reward_Mean_Mouse_KO*100,200,KO_color,'filled');
plot([mean_ALT-SEM_ALT mean_ALT+SEM_ALT],[mean_MP mean_MP],'r')
plot([mean_ALT mean_ALT],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Reward) Alternate')   
ylabel('P(Reward) Predictive')
xlim([0,80])
xticks(0:10:80)
ylim([0,80])
line([0 80],[0 80],'Color','k')
axis square

%% reward: pure predictive WT v.s. KO

WT_Reward=[];
KO_Reward=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
% Include File Locations Here

KOfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\mp\KO\data','beh_cut.mat');
WTfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\mp\WT\data','beh_cut.mat');

for i=1:length(WTfilenames)
    load(WTfilenames{i});
    if sessionData.nTrials>50
        WT_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
end
for i=1:length(KOfilenames)
    load(KOfilenames{i});
    if sessionData.nTrials>50
        KO_Reward(i,:)=sum(trials.reward)/sessionData.nTrials;
    end
end

% C1 for WT, c2 for KO
c1 = [1	1	1	1	1	1	1	1	1	1	2	2	2	2	2	2	2	2	2	2	2	2	3	3	3	3	3	3	3	3	3	4	4	4	4	4	4	4	4	4	4	4	5	5	5	5	5	5	5	5	6	6	6	6	6	6	6	6	6	6	6	7	7	7	7	7	7	7	7	7	7	7	8	8	8	8	8	8	8	8	8	8	9	9	9	9	9	9	9	10	10	10	10	10	11	11	11	11	11	12	12	12	12	12	13	13	13	13	13	13	13	13	13	13	13	14	14	14	14	14	14	14	14	14	14	15	15	15	15	15	15	16	16	16	16	16	16	16	16];
c2=[1   1	1	1	1	1	1	1	1	2	2	2	2	2	2	2	2	2	3	3	3	3	3	4	4	4	4	4	4	4	5	5	5	5	5	5	5	5	5	6	6	6	6	6	6	6	6	6	6	6	7	7	7	7	7	7	7	7	7	7	8	8	8	8	8	8	8	8	8	8	8	9	9	9	9	9	9	10	10	10	10	10	10	10	10	10	10	10	11	11	11	11	11	11	11	12	12	12	12	12	12	12	12	12	13	13	13	13	13	13	13	13	13	13	13	13	13	14	14	14	14	14	15	15	15	15	15	15	15	15	15	16	16	16	16	16	16	16	16	16	17	17	17	17	17	17	17	18	18	18	18	18	18	18	18	18	19	19	19	19	19	19	20	20	20	20	20	20	20	21	21	21	21	21	21	21	21	21	21	21];

for i=1:max(c1)
    WT_Group_Reward_Mean_Mouse(i)=nanmean(WT_Reward(c1==i));
end
for i=1:max(c2)
    KO_Group_Reward_Mean_Mouse(i)=nanmean(KO_Reward(c2==i));
end

mean_WT = 100*mean(WT_Group_Reward_Mean_Mouse);
mean_KO = 100*mean(KO_Group_Reward_Mean_Mouse);
SEM1 = 100*(std(WT_Group_Reward_Mean_Mouse)/sqrt(length(WT_Group_Reward_Mean_Mouse)));
SEM2 = 100*(std(KO_Group_Reward_Mean_Mouse)/sqrt(length(KO_Group_Reward_Mean_Mouse)));

%% bar graph
figure
hold on
b1 = bar(1,mean(mean_WT));
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(WT_Group_Reward_Mean_Mouse)),WT_Group_Reward_Mean_Mouse*100,200,WT_color,'filled')
errorbar(1,mean(mean_WT),SEM1,'_','Color','k','CapSize',80)

b2 = bar(2,mean(mean_KO));
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(KO_Group_Reward_Mean_Mouse)),KO_Group_Reward_Mean_Mouse*100,200,KO_color,'filled')
errorbar(2,mean(mean_KO),SEM2,'_','Color','k','CapSize',80)
title('P(Switch) during Predictive')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

print('supp-preward_predictive','-depsc','-vector')