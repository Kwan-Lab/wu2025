% Code used to generate Scatterplot comparing Switch Rates between blocks 
%% set up figure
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
    'DefaultAxesTickLength', [0.02 0.025],...
    'DefaultLineLineWidth',3);

% set the tickdirs to go out - need to run these lines in this specific order
set(groot, 'DefaultAxesTickDir', 'out');
set(groot, 'DefaultAxesTickDirMode', 'manual');
set(0,'defaultfigureposition',[40 40 1200 800]);

% colormap
% add current path with underlying folders
addpath(genpath(pwd));

colors=cbrewer('seq','YlOrRd',256);
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];

%% WT pswitch: Predictive v.s. WSLS

MP_Group=[];
WSLS_Group=[];

% Include File Locations Here

MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\WT','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\WT','WSLS_beh_cut.mat');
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
Groupdiff=WSLS_Group-MP_Group;
Switching_Percent_Diff=nansum(WSLS_Group(:,[2,4])-MP_Group(:,[2,4]),2);
Staying_Percent_Diff=nansum(WSLS_Group(:,[1,3])-MP_Group(:,[1,3]),2);
% c=[1,2,3,4,3,4,3,4,5,5,5,5,5,5,5,5,6,7,7,8,8,9,9,10,10,10,10,11,11,11,11,11,12,13,13,13,13,13,13,14,14,15,15,16,16,16,16,17,18,19,19,19,19,19,19,20,20,20,20,21,21,21,22,22,23,23,23,24,24,24,25,25,25,26,26,26,27,27,27,28,28,29,29,2,3];

c=[1,1,1,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,4,4,4,4,5,5,5,5,5,5,6,7,8,8,8,8,8,9,9,9,9,9,10,10,10,10,11,11,11,11,11,11,11,11,12,12,13,14,15,16,15,16,15,16,10,17,18,18,19,19,20,20,21,21,21,21,22,22,22,22,22,23,24,24,24,24,24,24,25,25,26,26,27,27,27,27,30,30,30,30,30,30,31,31,31,31,32,32,32,33,33,34,34,34,35,35,35,36,36,36,37,37,37,38,38,38,28,28,29,29,14];
WSLS_Group_Mean=sum(WSLS_Group(:,[2,4]),2);
MP_Group_Mean=sum(MP_Group(:,[2,4]),2);
WSLS_Group_Mean_Mouse=[];
MP_Group_Mean_Mouse=[];
for i=1:max(c)
    WSLS_Group_Mean_Mouse(i)=nanmean(WSLS_Group_Mean(c==i));
    MP_Group_Mean_Mouse(i)=nanmean(MP_Group_Mean(c==i));
end
mean_WSLS = mean(WSLS_Group_Mean_Mouse);
mean_MP = mean(MP_Group_Mean_Mouse);
SEM_WSLS = std(WSLS_Group_Mean_Mouse)/sqrt(length(WSLS_Group_Mean_Mouse));
SEM_MP = std(MP_Group_Mean_Mouse)/sqrt(length(MP_Group_Mean_Mouse));


f2=figure;
hold on
title('P(Switch) during Predictive v. WSLS')
scatter(WSLS_Group_Mean_Mouse(WSLS_Group_Mean_Mouse>MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(WSLS_Group_Mean_Mouse>MP_Group_Mean_Mouse),200,WT_color,'filled');
scatter(WSLS_Group_Mean_Mouse(WSLS_Group_Mean_Mouse<MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(WSLS_Group_Mean_Mouse<MP_Group_Mean_Mouse),200,WT_color,'filled');
plot([mean_WSLS-SEM_WSLS mean_WSLS+SEM_WSLS],[mean_MP mean_MP],'r')
plot([mean_WSLS mean_WSLS],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Switch) WSLS')
ylabel('P(Switch) Predictive')
line([0 80],[0 80],'Color','k')
axis square


%% WSLS WT: SEX DIFFERENCE
s = [1 1 0 0 0 0 0 0 0 1 1 1 NaN NaN NaN NaN NaN 0 0 0 0 0 0 0 NaN NaN 1 0 0 1 1 0 0 0 1 1 1 1];
WSLS_Group_Mean_Mouse_male = WSLS_Group_Mean_Mouse(s == 1);
WSLS_Group_Mean_Mouse_female = WSLS_Group_Mean_Mouse(s == 0);

% bar graph
figure
hold on
bar(1,mean(WSLS_Group_Mean_Mouse_male),'b')
swarmchart(ones(length(WSLS_Group_Mean_Mouse_male)),WSLS_Group_Mean_Mouse_male,200,'k','filled')
SEM1 = std(WSLS_Group_Mean_Mouse_male)/sqrt(length(WSLS_Group_Mean_Mouse_male));
errorbar(1,mean(WSLS_Group_Mean_Mouse_male),SEM1,'_','Color','k','CapSize',50)

bar(2,mean(WSLS_Group_Mean_Mouse_female),'r')
swarmchart(2*ones(length(WSLS_Group_Mean_Mouse_female)),WSLS_Group_Mean_Mouse_female,200,'k','filled')
SEM2 = std(WSLS_Group_Mean_Mouse_female)/sqrt(length(WSLS_Group_Mean_Mouse_female));
errorbar(2,mean(WSLS_Group_Mean_Mouse_female),SEM2,'_','Color','k','CapSize',50)
title('P(Switch) in WSLS between male and female (Scn2a+/+)')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Male','Female'})
xlim([0,3])

ranksum(WSLS_Group_Mean_Mouse_male,WSLS_Group_Mean_Mouse_female)


%% KO pswitch: Predictive v.s. WSLS
MP_Group=[];
WSLS_Group=[];
% Include File Locations Here

MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\KO','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\KO','WSLS_beh_cut.mat');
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

c=[1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,5,5,5,5,6,6,6,6,6,7,7,7,7,7,8,8,8,8,8,9,9,10,10,10,10,10,11,11,11,11,12,12,12,12,12,13,13,13,13,13,14,14,14,14,14,15,15,15,15,15,15,15,16,16,16,16,16,17,17,17,17,17,18,18,18,18,18,9,19,19,20,20,20,20,21,22,22,23,23,23,24,24,25,25,25,25,25,25];
WSLS_Group_Mean=sum(WSLS_Group(:,[2,4]),2);
MP_Group_Mean=sum(MP_Group(:,[2,4]),2);
WSLS_Group_Mean_Mouse=[];
MP_Group_Mean_Mouse=[];
for i=1:(max(c)-1)
    WSLS_Group_Mean_Mouse(i)=nanmean(WSLS_Group_Mean(c==i));
    MP_Group_Mean_Mouse(i)=nanmean(MP_Group_Mean(c==i));
end
mean_WSLS = nanmean(WSLS_Group_Mean_Mouse);
mean_MP = nanmean(MP_Group_Mean_Mouse);
SEM_WSLS = nanstd(WSLS_Group_Mean_Mouse)/sqrt(length(WSLS_Group_Mean_Mouse));
SEM_MP = nanstd(MP_Group_Mean_Mouse)/sqrt(length(MP_Group_Mean_Mouse));
f2=figure;
hold on
title('P(Switch) during Predictive v. WSLS')
scatter(WSLS_Group_Mean_Mouse(WSLS_Group_Mean_Mouse>MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(WSLS_Group_Mean_Mouse>MP_Group_Mean_Mouse),200,KO_color,'filled');
scatter(WSLS_Group_Mean_Mouse(WSLS_Group_Mean_Mouse<MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(WSLS_Group_Mean_Mouse<MP_Group_Mean_Mouse),200,KO_color,'filled');
plot([mean_WSLS-SEM_WSLS mean_WSLS+SEM_WSLS],[mean_MP mean_MP],'r')
plot([mean_WSLS mean_WSLS],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Switch) WSLS')
ylabel('P(Switch) Predictive')
line([0 80],[0 80],'Color','k')
axis square

%% WSLS KO: SEX DIFFERENCE
s = [1 0 0 0 0 0 0 0 1 1 1 1 1 1 1 1 1 1 NaN NaN NaN NaN NaN NaN NaN];
WSLS_Group_Mean_Mouse_male = WSLS_Group_Mean_Mouse(s == 1);
WSLS_Group_Mean_Mouse_female = WSLS_Group_Mean_Mouse(s == 0);

% bar graph
figure
hold on
bar(1,mean(WSLS_Group_Mean_Mouse_male),'b')
swarmchart(ones(length(WSLS_Group_Mean_Mouse_male)),WSLS_Group_Mean_Mouse_male,30,'k','filled')
SEM1 = std(WSLS_Group_Mean_Mouse_male)/sqrt(length(WSLS_Group_Mean_Mouse_male));
errorbar(1,mean(WSLS_Group_Mean_Mouse_male),SEM1,'_','Color','k','CapSize',50)

bar(2,mean(WSLS_Group_Mean_Mouse_female),'r')
swarmchart(2*ones(length(WSLS_Group_Mean_Mouse_female)),WSLS_Group_Mean_Mouse_female,30,'k','filled')
SEM2 = std(WSLS_Group_Mean_Mouse_female)/sqrt(length(WSLS_Group_Mean_Mouse_female));
errorbar(2,mean(WSLS_Group_Mean_Mouse_female),SEM2,'_','Color','k','CapSize',50)
title('P(Switch) in WSLS between male and female (Scn2a+/-)')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Male','Female'})
xlim([0,3])
ylim([0 80])

ranksum(WSLS_Group_Mean_Mouse_male,WSLS_Group_Mean_Mouse_female)

%% WT pswitch: Predictive v.s. ALT
MP_Group=[];
Alt_Group=[];
% Include File Locations Here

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
mean_ALT = mean(Alt_Group_Mean_Mouse)
mean_MP = mean(MP_Group_Mean_Mouse)
SEM_ALT = std(Alt_Group_Mean_Mouse)/sqrt(length(Alt_Group_Mean_Mouse))
SEM_MP = std(MP_Group_Mean_Mouse)/sqrt(length(MP_Group_Mean_Mouse))

f2=figure;
hold on
title('P(Switch) during Preditive v. Alternate')
scatter(Alt_Group_Mean_Mouse(Alt_Group_Mean_Mouse>MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(Alt_Group_Mean_Mouse>MP_Group_Mean_Mouse),200,WT_color,'filled');
scatter(Alt_Group_Mean_Mouse(Alt_Group_Mean_Mouse<MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(Alt_Group_Mean_Mouse<MP_Group_Mean_Mouse),200,WT_color,'filled');
plot([mean_ALT-SEM_ALT mean_ALT+SEM_ALT],[mean_MP mean_MP],'r')
plot([mean_ALT mean_ALT],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Switch) Alternate')
xticks(0:10:80)
ylabel('P(Switch) Predictive')
line([0 80],[0 80],'Color','k')
axis square
%% ALT WT: SEX DIFFERENCE
s = [1 1 0 0 0 0 1 1 1 NaN NaN 0 0 1 1];
ALT_Group_Mean_Mouse_male = Alt_Group_Mean_Mouse(s == 1);
ALT_Group_Mean_Mouse_female = Alt_Group_Mean_Mouse(s == 0);

% bar graph
figure
hold on
bar(1,mean(ALT_Group_Mean_Mouse_male),'b')
swarmchart(ones(length(ALT_Group_Mean_Mouse_male)),ALT_Group_Mean_Mouse_male,200,'k','filled')
SEM1 = std(ALT_Group_Mean_Mouse_male)/sqrt(length(ALT_Group_Mean_Mouse_male));
errorbar(1,mean(ALT_Group_Mean_Mouse_male),SEM1,'_','Color','k','CapSize',80)

bar(2,mean(ALT_Group_Mean_Mouse_female),'r')
swarmchart(2*ones(length(ALT_Group_Mean_Mouse_female)),ALT_Group_Mean_Mouse_female,200,'k','filled')
SEM2 = std(ALT_Group_Mean_Mouse_female)/sqrt(length(ALT_Group_Mean_Mouse_female));
errorbar(2,mean(ALT_Group_Mean_Mouse_female),SEM2,'_','Color','k','CapSize',80)
title('P(Switch) in ALT between male and female (Scn2a+/+)')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Male','Female'})
xlim([0,3])
ylim([0 80])

ranksum(ALT_Group_Mean_Mouse_male,ALT_Group_Mean_Mouse_female)


%% KO pswitch: Predictive v.s. ALT
MP_Group=[];
Alt_Group=[];
% Include File Locations Here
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
Alt_Group_Mean_Mouse=[];
MP_Group_Mean_Mouse=[];

for i=1:max(c)
    Alt_Group_Mean_Mouse(i)=nanmean(Alt_Group_Mean(c==i));
    MP_Group_Mean_Mouse( i)=nanmean(MP_Group_Mean(c==i));
end
mean_ALT = mean(Alt_Group_Mean_Mouse)
mean_MP = mean(MP_Group_Mean_Mouse)
SEM_ALT = std(Alt_Group_Mean_Mouse)/sqrt(length(Alt_Group_Mean_Mouse))
SEM_MP = std(MP_Group_Mean_Mouse)/sqrt(length(MP_Group_Mean_Mouse))

f2=figure;
hold on
title('P(Switch) during Predictive v. Alternate')
scatter(Alt_Group_Mean_Mouse(Alt_Group_Mean_Mouse>MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(Alt_Group_Mean_Mouse>MP_Group_Mean_Mouse),200,KO_color,'filled');
scatter(Alt_Group_Mean_Mouse(Alt_Group_Mean_Mouse<MP_Group_Mean_Mouse),MP_Group_Mean_Mouse(Alt_Group_Mean_Mouse<MP_Group_Mean_Mouse),200,KO_color,'filled');
plot([mean_ALT-SEM_ALT mean_ALT+SEM_ALT],[mean_MP mean_MP],'r')
plot([mean_ALT mean_ALT],[mean_MP-SEM_MP, mean_MP+SEM_MP],'r')
xlabel('P(Switch) Alternate')
xticks(0:10:80)
ylabel('P(Switch) Predictive')
line([0 80],[0 80],'Color','k')
axis square

%% ALT KO: SEX DIFFERENCE
s = [1 0 0 0 0 1 1 1];
ALT_Group_Mean_Mouse_male = Alt_Group_Mean_Mouse(s == 1);
ALT_Group_Mean_Mouse_female = Alt_Group_Mean_Mouse(s == 0);

% bar graph
figure
hold on
bar(1,mean(ALT_Group_Mean_Mouse_male),'b')
swarmchart(ones(length(ALT_Group_Mean_Mouse_male)),ALT_Group_Mean_Mouse_male,200,'k','filled')
SEM1 = std(ALT_Group_Mean_Mouse_male)/sqrt(length(ALT_Group_Mean_Mouse_male));
errorbar(1,mean(ALT_Group_Mean_Mouse_male),SEM1,'_','Color','k','CapSize',80)

bar(2,mean(ALT_Group_Mean_Mouse_female),'r')
swarmchart(2*ones(length(ALT_Group_Mean_Mouse_female)),ALT_Group_Mean_Mouse_female,200,'k','filled')
SEM2 = std(ALT_Group_Mean_Mouse_female)/sqrt(length(ALT_Group_Mean_Mouse_female));
errorbar(2,mean(ALT_Group_Mean_Mouse_female),SEM2,'_','Color','k','CapSize',80)
title('P(Switch) in ALT between male and female (Scn2a+/-)')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Male','Female'})
xlim([0,3])
ylim([0 80])

ranksum(ALT_Group_Mean_Mouse_male,ALT_Group_Mean_Mouse_female)

%% Pure predictive comparison: KO v.s. WT
%% pswitch

WT_Group=[];
KO_Group=[];
WT_color = [160/255 160/255 164/255];
KO_color = [144/255 191/255 249/255];
% Include File Locations Here

KOfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\mp\KO\data','beh_cut.mat');
WTfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\mp\WT\data','beh_cut.mat');
for i=1:length(WTfilenames)
    load(WTfilenames{i});
    [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
    WT_Group(i,:)=[WST,WSW,LST,LSW];
end
for i=1:length(KOfilenames)
    load(KOfilenames{i});
    [WST,WSW,LST,LSW]=winStayLoseSwitch(stats);
    KO_Group(i,:)=[WST,WSW,LST,LSW];
end

Switching_Percent=nansum(WT_Group(:,[2,4]),2);
Staying_Percent=nansum(WT_Group(:,[1,3]),2);
Switching_Percent_KO=nansum(KO_Group(:,[2,4]),2);
Staying_Percent_KO=nansum(KO_Group(:,[1,3]),2);

% C1 for WT, c2 for KO
c1 = [1	1	1	1	1	1	1	1	1	1	2	2	2	2	2	2	2	2	2	2	2	2	3	3	3	3	3	3	3	3	3	4	4	4	4	4	4	4	4	4	4	4	5	5	5	5	5	5	5	5	6	6	6	6	6	6	6	6	6	6	6	7	7	7	7	7	7	7	7	7	7	7	8	8	8	8	8	8	8	8	8	8	9	9	9	9	9	9	9	10	10	10	10	10	11	11	11	11	11	12	12	12	12	12	13	13	13	13	13	13	13	13	13	13	13	14	14	14	14	14	14	14	14	14	14	15	15	15	15	15	15	16	16	16	16	16	16	16	16];
c2=[1	1	1	1	1	1	1	1	1	2	2	2	2	2	2	2	2	2	3	3	3	3	3	4	4	4	4	4	4	4	5	5	5	5	5	5	5	5	5	6	6	6	6	6	6	6	6	6	6	6	7	7	7	7	7	7	7	7	7	7	8	8	8	8	8	8	8	8	8	8	8	9	9	9	9	9	9	10	10	10	10	10	10	10	10	10	10	10	11	11	11	11	11	11	11	12	12	12	12	12	12	12	12	12	13	13	13	13	13	13	13	13	13	13	13	13	13	14	14	14	14	14	15	15	15	15	15	15	15	15	15	16	16	16	16	16	16	16	16	16	17	17	17	17	17	17	17	18	18	18	18	18	18	18	18	18	19	19	19	19	19	19	20	20	20	20	20	20	20	21	21	21	21	21	21	21	21	21	21	21];

for i=1:max(c1)
    WT_pswitch_Mean_Mouse(i)=nanmean(Switching_Percent(c1==i));
end

for i=1:max(c2)
    KO_pswitch_Mean_Mouse(i)=nanmean(Switching_Percent_KO(c2==i));
end
mean_WT = mean(WT_pswitch_Mean_Mouse);
mean_KO = mean(KO_pswitch_Mean_Mouse);
SEM_WT = std(WT_pswitch_Mean_Mouse)/sqrt(length(WT_pswitch_Mean_Mouse));
SEM_KO = std(KO_pswitch_Mean_Mouse)/sqrt(length(KO_pswitch_Mean_Mouse));

%% bar graph
figure
hold on
b1 = bar(1,mean(mean_WT));
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(WT_pswitch_Mean_Mouse)),WT_pswitch_Mean_Mouse,200,WT_color,'filled')
errorbar(1,mean(mean_WT),SEM_WT,'_','Color','k','CapSize',80)

b2 = bar(2,mean(mean_KO));
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(KO_pswitch_Mean_Mouse)),KO_pswitch_Mean_Mouse,200,KO_color,'filled')
errorbar(2,mean(mean_KO),SEM_KO,'_','Color','k','CapSize',80)
title('P(Switch) during Predictive')
ylabel('P(Switch)')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 70])

print('supp-pswitch_predictive','-depsc','-vector')

%% chi-square test: for each session
% WT
% the proportion of switch in predictive v.s. WSLS
% Include File Locations Here

MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\WT','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\WT','WSLS_beh_cut.mat');
for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch_count(stats);
        MP_Group(i,:)=[WST,WSW,LST,LSW];
    end
    load(WSLSfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch_count(stats);
        WSLS_Group(i,:)=[WST,WSW,LST,LSW];
    end
end
for i=1:length(WSLS_Group)
    if sum(WSLS_Group(i,:))==0 || sum(MP_Group(i,:))==0
        MP_Group(i,:)=NaN;
        WSLS_Group(i,:)=NaN;
    end
end
Switching_MP = sum(MP_Group(:,[2,4]),2);
Switching_WSLS = sum(WSLS_Group(:,[2,4]),2);
noSwi_MP = sum(MP_Group(:,[1,3]),2);
noSwi_WSLS = sum(WSLS_Group(:,[1,3]),2);
alltrial_MP = sum(MP_Group,2);
alltrial_WSLS = sum(WSLS_Group,2);

for n = 1:130
    observed = [Switching_MP(n),noSwi_MP(n); Switching_WSLS(n),noSwi_WSLS(n)];
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    total = sum(observed, 'all');
    % Compute totals
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    total = sum(observed, 'all');
    
    % Compute expected counts
    expected = (row_totals * col_totals) / total;
    
    % Compute chi-square statistic
    chi2stat = sum((observed - expected).^2 ./ expected, 'all');
    
    % Degrees of freedom
    df = (size(observed,1) - 1) * (size(observed,2) - 1);
    
    % Compute p-value
    p(n) = 1 - chi2cdf(chi2stat, df);
    clear observed
end
WT_chi_prop = sum(p<=0.05)/length(p)

%% per animal WT
c=[1,1,1,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,4,4,4,4,5,5,5,5,5,5,6,7,8,8,8,8,8,9,9,9,9,9,10,10,10,10,11,11,11,11,11,11,11,11,12,12,13,14,15,16,15,16,15,16,10,17,18,18,19,19,20,20,21,21,21,21,22,22,22,22,22,23,24,24,24,24,24,24,25,25,26,26,27,27,27,27,30,30,30,30,30,30,31,31,31,31,32,32,32,33,33,34,34,34,35,35,35,36,36,36,37,37,37,38,38,38,28,28,29,29,14];

for a = 1:max(c)
    observed = [sum(Switching_MP(c == a)),sum(noSwi_MP(c == a)); sum(Switching_WSLS(c==a)),sum(noSwi_WSLS(c == a))];
    % Compute totals
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    total = sum(observed, 'all');
    
    % Compute expected counts
    expected = (row_totals * col_totals) / total;
    
    % Compute chi-square statistic
    chi2stat = sum((observed - expected).^2 ./ expected, 'all');
    
    % Degrees of freedom
    df = (size(observed,1) - 1) * (size(observed,2) - 1);
    
    % Compute p-value
    p_animal(a) = 1 - chi2cdf(chi2stat, df);
    clear observed
end
WT_animal_chi_prop = sum(p_animal<=0.05)/length(p_animal)


%% chi-square test: for each session
% KO
clearvars -except p_animal p WT_animal_chi_prop WT_chi_prop WT_color KO_color
MPfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\KO','MP_beh_cut.mat');
WSLSfilenames=extractFileNamesWithEnding('G:\logfile 9.13\all logfiles\MP_WSLS\KO','WSLS_beh_cut.mat');

for i=1:length(MPfilenames)
    load(MPfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch_count(stats);
        MP_Group(i,:)=[WST,WSW,LST,LSW];
    end
    load(WSLSfilenames{i});
    if sessionData.nTrials>50
        [WST,WSW,LST,LSW]=winStayLoseSwitch_count(stats);
        WSLS_Group(i,:)=[WST,WSW,LST,LSW];
    end
end
% for i=1:length(WSLS_Group)
%     if sum(WSLS_Group(i,:))==0 || sum(MP_Group(i,:))==0
%         MP_Group(i,:)=NaN;
%         WSLS_Group(i,:)=NaN;
%     end
% end
Switching_MP = sum(MP_Group(:,[2,4]),2);
Switching_WSLS = sum(WSLS_Group(:,[2,4]),2);
noSwi_MP = sum(MP_Group(:,[1,3]),2);
noSwi_WSLS = sum(WSLS_Group(:,[1,3]),2);

for n = 1:108
    observed = [Switching_MP(n),noSwi_MP(n); Switching_WSLS(n),noSwi_WSLS(n)];
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    total = sum(observed, 'all');
    % Compute totals
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    total = sum(observed, 'all');
    
    % Compute expected counts
    expected = (row_totals * col_totals) / total;
    
    % Compute chi-square statistic
    chi2stat = sum((observed - expected).^2 ./ expected, 'all');
    
    % Degrees of freedom
    df = (size(observed,1) - 1) * (size(observed,2) - 1);
    
    % Compute p-value
    p_KO(n) = 1 - chi2cdf(chi2stat, df);
    clear observed
end
KO_chi_prop = sum(p_KO<=0.05)/length(p_KO)

%% chi-test per animal: KO

c=[1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,3,3,4,4,4,5,5,5,5,6,6,6,6,6,7,7,7,7,7,8,8,8,8,8,9,9,10,10,10,10,10,11,11,11,11,12,12,12,12,12,13,13,13,13,13,14,14,14,14,14,15,15,15,15,15,15,15,16,16,16,16,16,17,17,17,17,17,18,18,18,18,18,9,19,19,20,20,20,20,21,22,22,23,23,23,24,24,25,25,25,25,25,25];
for a = 1:max(c)
    observed = [sum(Switching_MP(c == a)),sum(noSwi_MP(c == a)); sum(Switching_WSLS(c==a)),sum(noSwi_WSLS(c == a))];
    % Compute totals
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    total = sum(observed, 'all');
    
    % Compute expected counts
    expected = (row_totals * col_totals) / total;
    
    % Compute chi-square statistic
    chi2stat = sum((observed - expected).^2 ./ expected, 'all');
    
    % Degrees of freedom
    df = (size(observed,1) - 1) * (size(observed,2) - 1);
    
    % Compute p-value
    p_animal_KO(a) = 1 - chi2cdf(chi2stat, df);
    clear observed
end
KO_animal_chi_prop = sum(p_animal_KO<=0.05)/length(p_animal_KO)

%% bar plot
SEM_WT = std(p_animal)/sqrt(length(p_animal));
SEM_KO = std(p_animal_KO)/sqrt(length(p_animal_KO));

figure
hold on
b1 = bar(1,mean(p_animal));
b1.FaceColor = WT_color;
b1.FaceAlpha = 0.5;
swarmchart(ones(length(p_animal)),p_animal,200,WT_color,'filled')
errorbar(1,mean(p_animal),SEM_WT,'_','Color','k','CapSize',80)

b2 = bar(2,mean(p_animal_KO));
b2.FaceColor = KO_color;
b2.FaceAlpha = 0.5;
swarmchart(2*ones(length(p_animal_KO)),p_animal_KO,200,KO_color,'filled')
errorbar(2,mean(p_animal_KO),SEM_KO,'_','Color','k','CapSize',80)
title('Chi-test per animal')
ylabel('p value')
xticks([1 2])
xticklabels({'Scn2a+/+','Scn2a+/-'})
xlim([0,3])
ylim([0 1])