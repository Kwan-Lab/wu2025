function [winStayPercentage,winSwitchPercentage,loseStayPercentage,loseSwitchPercentage]=winStayLoseSwitch(stats)

    % Binary outcome sequence (0 - lose, 1 - win)
    outcomes = stats.c(:,1); 
    reward=stats.r;

    % Initialize counters
    totalTrials = 0;
    winStayCount = 0;
    winSwitchCount = 0;
    loseStayCount = 0;

    loseSwitchCount = 0;

    % Iterate through the outcomes
    for i = 2:length(outcomes)
        if isnan(reward(i-1))==0 && isnan(reward(i))==0

            totalTrials = totalTrials + 1;

            % Check win-stay condition
            if outcomes(i) == outcomes(i-1) && reward(i-1) == 1
                winStayCount = winStayCount + 1;
            elseif outcomes(i) ~= outcomes(i-1) && reward(i-1) ==1
                winSwitchCount = winSwitchCount + 1;
            elseif outcomes(i) ~= outcomes(i-1) && reward(i-1) ==0
                loseSwitchCount = loseSwitchCount + 1;
            elseif outcomes(i) == outcomes(i-1) && reward(i-1) ==0
                loseStayCount = loseStayCount + 1;
            end
        end
    end

    % Calculate percentages
    winStayPercentage = (winStayCount / totalTrials) * 100;
    winSwitchPercentage = (winSwitchCount / totalTrials) * 100;
    loseStayPercentage = (loseStayCount / totalTrials) * 100;
    loseSwitchPercentage = (loseSwitchCount / totalTrials) * 100;


    % Display results
    % fprintf('Win-Stay Percentage: %.2f%%\n', winStayPercentage);
    % fprintf('Win-Switch Percentage: %.2f%%\n', winSwitchPercentage);
    % fprintf('Lose-Stay Percentage: %.2f%%\n', loseStayPercentage);
    % fprintf('Lose-Switch Percentage: %.2f%%\n', loseSwitchPercentage);

end