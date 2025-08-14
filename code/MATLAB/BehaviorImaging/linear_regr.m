function [ output ] = linear_regr ( signal, t, event, eventTime, trialSubset, params)
% % linear_regr %
%% change the regression equation to Sul et al.2011
%PURPOSE:   Multiple lienar regression
%AUTHORS:   AC Kwan 170515
%
%INPUT ARGUMENTS
%   signal:         time-series signal (e.g., dF/F)
%   t:              time points corresponding to the signal
%   event:          event, dummy-coded (e.g., for choice, left=-1, right=1)
%                   %currently can handle up to 2 types of events, e.g., choice and outcome
%   eventTime:      the event times
%   trialSubset:    the subset of trials to investigate, all else set to NaN
%   params.window:  the time window around which to align signal
%   params.nback:   consider events from up to this # trials back


%OUTPUT ARGUMENTS
%   output:         structure containing regression analysis results
%
% To plot the output, use MP_plot_regr().

%% interpolate signal

window=params.window;

% interpolate the signal to a finer time scale
% interdt=0.1;
% intert=[t(1):interdt:t(end)]';
% 
% % t might contain similar time point
% %[t,index] = unique(t);
% intersig=interp1(t,signal',intert);

% align signal to the event
% use window slightly wider than the regression, so regression analysis
% won't run into the boundaries of this variable
% [sigbyTrial, tbyTrial]=align_signal(intert,intersig,eventTime,[window(1)-1 window(end)+1]);
% [sigbyTrial, timeTrial] = align_signal(actualTriggerTimes,allSig',all_trialData.cueTimes,window);


%% test-delete after
tempSig=[];tempTime=[];tempEvent=[];
nEvent = numel(eventTime);  %number of events
for j=1:numel(eventTime)
    relTime=t-eventTime(j);     %time relative to the event
    if any(signal(relTime>=window(1) & relTime<=window(end))>100 | ... 
            signal(relTime>=window(1) & relTime<=window(end))<-100) % screen the signal,only signal within[-100 100], the trial can be used
        nEvent = nEvent - 1;
        j
        continue
    end
%         tempSig=[tempSig; signal(relTime>=window(1) & relTime<=window(end))];
%         tempTime=[tempTime; relTime(relTime>=window(1) & relTime<=window(end))];
%         tempEvent=[tempEvent; j*ones(sum(relTime>=window(1) & relTime<=window(end)),1)];    %the event# associated with this signal segment
    index = find(relTime>=window(1)==1,1);
    tempSig=[tempSig; signal(index:index+240)];
    tempTime=[tempTime; relTime(index:index+240)];
    tempEvent=[tempEvent; j*ones(241,1)];  
    %mean value for entire window for each trial
    valbyTrial(j,1)=nanmean(signal(relTime>=window(1) & relTime<=window(end)));
end

    % plot
%     figure;plot(-2:1/30:6,mean(tempSig,1));

    % separate from rewarded trials and unrewarded trials - make a new
    % event matrix

valid_trial = unique(tempEvent);
new_event = [];
for i = 1:length(event)
    if ismember(i,tempEvent)
        new_event = [new_event;event(i,:)];
    end
end
    %% plot reward and noreward
%     reward_logical = new_event(:,2,:)==1;
%     noreward_logical = new_event(:,2,:)==0;
%     % at time 2, what is the signal in rewarded trials
%     reward_sig = tempSig(reward_logical,:);
%     noreward_sig = tempSig(noreward_logical,:);
%     
%     figure;scatter(ones(106,1),reward_sig(:,121));
%     hold on;scatter(-ones(298,1),noreward_sig(:,121));
%     xlim([-2 2]);
% 
%     figure;scatter(ones(106,1),reward_sig(:,151));
%     hold on;scatter(zeros(298,1),noreward_sig(:,151));
%     semreward = std(reward_sig(:,151)) / sqrt(size(reward_sig(:,151), 1));
%     semnoreward = std(noreward_sig(:,151)) / sqrt(size(noreward_sig(:,151), 1));
%     errorbar(1, nanmean(reward_sig(:,151)), semreward, 'r', 'LineStyle', 'none', 'LineWidth', 2);
%     errorbar(0, nanmean(noreward_sig(:,151)), semnoreward, 'b', 'LineStyle', 'none', 'LineWidth', 2);
%     xlim([-1 2]);ylim([-10 40]);
%     ylabel('%dF/F');
% 
%     figure;plot(tempTime(reward_logical,:),reward_sig,':r');
%     hold on;plot(tempTime(noreward_logical,:),noreward_sig,':b');
%     hold on; plot(tempTime(3,:),nanmean(reward_sig,1),'y');
%     hold on; plot(tempTime(2,:),nanmean(noreward_sig,1),'g');
%     xlabel('Time from Cue');
%     ylabel('%dF/F');
%     xlim([-2 6]);
%     % use PSTH to plot 
%     figure;scatter(ones(106,1),psth(31).sig{1,1})


%% the factors in the linear regression

output.numPredictor=size(event,2);  %number of predictor
output.nback = params.nback;
output.interaction = params.interaction;

factors=[];
factors = new_event;
% for j=1:output.numPredictor
%     event(~trialSubset,j)=nan;        %if event is not part of trialSubset to analyze, set to NaN
%     factors = [factors event(:,j)];
%     
%     if output.numPredictor == 1 || output.numPredictor == 2
%         for k=1:output.nback
%             event_kback=[NaN(k,1); event(1:end-k,j)];     %event k-back
%             factors = [factors event_kback];
%         end
%     end
% end

if output.numPredictor==1
    terms=[zeros(1,1+output.nback) ; eye(1+output.nback)]; %bias, c(n), c(n-1), c(n-2), c(n-3), ...
elseif output.numPredictor==2
    if params.interaction == true
        %bias, c(n), c(n-1), c(n-2), ..., r(n), r(n-1), r(n-2), ..., 
        terms=[zeros(1,(1+output.nback)*output.numPredictor) ; eye((1+output.nback)*output.numPredictor)];  
        %add interaction terms: c(n)xr(n), c(n-1)xr(n-1), ...
        terms=[terms; [eye(1+output.nback) eye(1+output.nback)]];
    else
        %bias, c(n), c(n-1), c(n-2), ..., r(n), r(n-1), r(n-2), ...
        terms=[zeros(1,(1+output.nback)*output.numPredictor) ; eye((1+output.nback)*output.numPredictor)];
    end
% elseif output.numPredictor ==3
%     if params.interaction == true
%         %bias, c(n), c(n-1), c(n-2), ..., r(n), r(n-1), r(n-2), ..., etc.
%         terms=[zeros(1,(1+output.nback)*output.numPredictor) ; eye((1+output.nback)*output.numPredictor)];   
%         %add interaction terms: c(n)xr(n), c(n-1)xr(n-1), ...
%         terms=[terms; [eye(1+output.nback) eye(1+output.nback) zeros(1+output.nback)]; [eye(1+output.nback) zeros(1+output.nback) eye(1+output.nback)]];
%     else
%         %bias, c(n), c(n-1), c(n-2), ..., r(n), r(n-1), r(n-2), ..., etc.
%         terms=[zeros(1,(1+output.nback)*output.numPredictor) ; eye((1+output.nback)*output.numPredictor)];
%     end
% else
%     error('This function does not handle more than 3 predictor events plus their interactions.');
% end
elseif output.numPredictor > 2 % this is the linear regression for RL latent variables
    disp('Linear regression model for RL latent variables');
    terms = [zeros(1, output.numPredictor);eye(output.numPredictor,output.numPredictor)];
end

%% parameters of the regression
step_dur = nanmean(diff(window));
step_size = step_dur;       %if step size is step duration, then doing this in non-overlapping windows
output.regr_time=[window(1)+step_dur/2:step_size:window(end)-step_dur/2]';
        
%% multiple linear regression with moving window 
% to see which behavioral events explain signal variability

warning('off','MATLAB:singularMatrix');
warning('off','stats:pvaluedw:ExactUnavailable');
for jj=1:numel(output.regr_time)% different time bins
%     idx1=sum(tbyTrial<=output.regr_time(jj)-step_dur/2);     %signal corresponding to current time step
%     idx2=sum(tbyTrial<(output.regr_time(jj)+step_dur/2));
%     tempsig=squeeze(nanmean(sigbyTrial(idx1:idx2,:),1));
% tempsig=squeeze(nanmean(tempSig(:,idx1:idx2),2));
    tempsig=squeeze(nanmean(tempSig(:,jj),2));
    try
        
       stats=regstats(tempsig,factors,terms);
         mdl = fitlm(factors,tempsig',terms);
        tbl=anova(mdl);
        for kk=1:size(terms,1)
            output.coeff(jj,kk)=stats.beta(kk);        %coefficient
            output.pval(jj,kk)=stats.tstat.pval(kk);   %pvalue for coefficient
            if kk == 1
                output.SumSq(jj,kk) = tbl.SumSq(end);  % last one is error term
            else
                output.SumSq(jj,kk) = tbl.SumSq(kk-1);
            end
        end
        output.mse = stats.mse;
        
    catch
        for kk=1:size(terms,1)
            output.coeff(jj,kk)=NaN;
            output.pval(jj,kk)=NaN;
            output.SumSq(jj,kk) = NaN;
        end
        output.mse = NaN;
    end
end
warning('on','MATLAB:singularMatrix');
warning('on','stats:pvaluedw:ExactUnavailable');

% plot the coefficient
% figure; plot(output.regr_time,output.coeff(:,3));xlabel('Time from Cue');ylabel('Coefficient');
% figure; plot(output.regr_time,output.pval(:,3));xlabel('Time from Cue');ylabel('p value');
end
