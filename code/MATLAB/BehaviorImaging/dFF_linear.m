%% fit the linear regression model per session
clear
% load behavior files

% load dFF files
logDatafile = 'G:\logfile 9.13\all logfiles\MP_WSLS\KO\M4889\4889_0812-phase3_MP_2A_WSLS_motor_beh_cut.mat';
cd 'G:\mp imaging data\imaging\KO\PT\M4889\0812WSLS';
load(logDatafile);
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
params.trigEvent5 = [NaN;stats.r(1:end-1)];
% C(n-1)*R(n-1)
params.trigEvent6 = params.trigEvent4 .* params.trigEvent5;
% Session Type: MP or WSLS; MP 1; WSLS -1;
params.trigEvent7 = mp_trial_logical(1:length(stats.r));
% Session Type x Cn: -1 or 0/
params.trigEvent8 = params.trigEvent7 .* params.trigEvent;
% Session Type x R(n): 
params.trigEvent9 = params.trigEvent7 .* params.trigEvent2;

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
tlabel={'C(n)','R(n)','C(n)xR(n)','C(n-1)','R(n-1)', 'C(n-1)xR(n-1)','Strategy','Strategy x C(n)','Strategy x R(n)'};

% multiple linear regression

for i = 1:numel(cells.dFF) % number of ROIs
    reg_cr(i)=linear_regr( cells.dFF{1,i}, actualTriggerTimes', RL_event, params.trigTime(1:length(stats.c)), trialMask, params);
end

 %% running control multilinear regression

cd 'G:\mp imaging data\imaging\KO\PT\M4889\0812WSLS\figure';
for i = 1:numel(cells.dFF)
    figure;
    for j = 1:reg_cr(i).numPredictor
        if j == 1
            subplot(4, 3, 1); hold on;
            title('C(n)');
        elseif j == 2
            subplot(4, 3, 4);hold on; % Position 3rd plot in a 4x3 grid
            title('R(n)');
        elseif j == 3
            subplot(4, 3, 7); hold on;% Position 5th plot in a 4x3 grid
            title('C(n)*R(n)');
        elseif j == 4
            subplot(4, 3, 2); hold on;
            title('C(n-1)');
        elseif j == 5
            subplot(4, 3, 5);hold on; % Position 4th plot in a 4x3 grid
            title('R(n-1)');
        elseif j == 6
            subplot(4, 3, 8);hold on; % Position 4th plot in a 4x3 grid
            title('C(n-1)*R(n-1)');
        elseif j == 7
            subplot(4, 3, 10);hold on; % Position 7th plot in a 4x3 grid
            title('Strategy');
        elseif j == 8
            subplot(4, 3, 11);hold on; % Position 8th plot in a 4x3 grid
            title('Strategy*C(n)');
        elseif j == 9
            subplot(4, 3, 12);hold on; % Position 8th plot in a 4x3 grid
            title('Strategy*R(n)');
        end
        plot(reg_cr(i).regr_time,reg_cr(i).coeff(:,j+1));
        plot([0 0],[-1 1],'k','LineWidth',1);
        xlim([-2 6]);
        ax = gca;
        ax.FontSize = 14;
        if ismember(j, [1, 2, 3, 7])
            if_ylabel = 1;
        else
            if_ylabel = 0;
        end
        if_xlabel = (j > 6); 
        
        if if_xlabel == 1
            xlabel('Time from Cue','FontSize',14);
        end
        if if_ylabel == 1
            ylabel('Coefficients','FontSize',14);
        end
    end
    fig_name = strcat('coefficient_',num2str(i),'.png');
     saveas(gcf,fig_name)
     close all;
end

for i = 1:numel(cells.dFF)
    figure;
    for j = 1:reg_cr(i).numPredictor
        if j == 1
            subplot(4, 3, 1); hold on;
            title('C(n)');
        elseif j == 2
            subplot(4, 3, 4);hold on; % Position 3rd plot in a 4x3 grid
            title('R(n)');
        elseif j == 3
            subplot(4, 3, 7); hold on;% Position 5th plot in a 4x3 grid
            title('C(n)*R(n)');
        elseif j == 4
            subplot(4, 3, 2); hold on;
            title('C(n-1)');
        elseif j == 5
            subplot(4, 3, 5);hold on; % Position 4th plot in a 4x3 grid
            title('R(n-1)');
        elseif j == 6
            subplot(4, 3, 8);hold on; % Position 4th plot in a 4x3 grid
            title('C(n-1)*R(n-1)');
        elseif j == 7
            subplot(4, 3, 10);hold on; % Position 7th plot in a 4x3 grid
            title('Strategy');
        elseif j == 8
            subplot(4, 3, 11);hold on; % Position 8th plot in a 4x3 grid
            title('Strategy*C(n)');
        elseif j == 9
            subplot(4, 3, 12);hold on; % Position 8th plot in a 4x3 grid
            title('Strategy*R(n)');
        end

        plot(reg_cr(i).regr_time,-log10(reg_cr(i).pval(:,j+1)));
        plot([0 0],[0 10],'k','LineWidth',1);
        plot([-2 6],[-log10(0.01) -log10(0.01)],'--k','LineWidth',1)
        xlim([-2 6]);
        ylim([0 5]);
        ax = gca;
        ax.FontSize = 14;
        if ismember(j, [1, 2, 3, 7])
            if_ylabel = 1;
        else
            if_ylabel = 0;
        end
        if_xlabel = (j > 6); 
        
        if if_xlabel == 1
            xlabel('Time from Cue','FontSize',14);
        end
        if if_ylabel == 1
            ylabel('-log(P value)','FontSize',14);
        end
    end
    fig_name = strcat('pval_',num2str(i),'.png');
    saveas(gcf,fig_name)
    close all;
end

% plot the p value (proportion)
pvalThresh = 0.01;
MP_plot_regr(reg_cr, [], pvalThresh,tlabel,params.xtitle);
saveas(gcf,'proportion')

%% save
cd ..
save 'linear.mat' reg_cr tlabel params
