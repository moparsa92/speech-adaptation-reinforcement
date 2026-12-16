% RLVAR_BEHAVIORAL  Speech error adaptation modulated by reinforcement feedback:
% behavioral analysis of formant (F1/F2) responses to auditory perturbations.
%
% Mohsen Parsa, 2026
%
% TASK
%   Words: HEP, HEAD, HECK. Trials come in sequences of 5 (short) or 7 (long) trials.
%   T2 and T3 are perturbed (F1 up, F2 down, toward HAP) and followed by a green or red circle.
%   All other trials are unperturbed with an empty circle.
%   Sequence type = feedback on T2 and T3: ++ (green, green), -- (red, red),
%   -+ (red, green), +- (green, red). Feedback is pre-assigned.
%
% DATA (for each participant and block)
%   expDesign.mat     trial position, sequence type, feedback, perturbation size
%   extVowelData.mat  checked vowel onset/offset, bad trials, Audapter F1/F2 tracks
%
% FORMANT CHANGE (as in Sreedhar & Daliri, 2025)
%   F(t)        = F1 or F2 of one trial at time t from vowel onset (Hz, from Audapter).
%   baseline(t) = the participant's normal F1 or F2 track for that word:
%                 unperturbed trials T1, T5, T6, T7 (not T4, it follows a perturbed trial),
%                 each stretched to 100 points, then averaged.
%   dF(t)       = F(t) - baseline(t)   (baseline stretched to the trial's duration)
%                 dF = 0: same as normal;  dF > 0: higher than normal;  dF < 0: lower.
%   Only the first 400 ms are used. Vowels < 400 ms and bad trials are excluded.
%   Early = mean dF over 0-100 ms.  Late = mean dF over 300-400 ms.
%   The shift raises F1 and lowers F2, so dF1 < 0 and dF2 > 0 oppose the perturbation.
%
% FIGURE 1 - Distance from baseline across the sequence
%   Distance = sqrt(dF1^2 + dF2^2), from the early or late mean change of each trial.
%   Rows: early and late window. Columns: short and long sequences.
%   Lines: sequence types, mean +/- SEM across participants, at each trial position T1-T7.
%   Grey band: perturbed trials. Circles below: feedback on each trial.
%
% FIGURE 2 - F1 and F2 change across the vowel
%   dF1(t) (top) and dF2(t) (bottom) over 0-400 ms, at T1 to T5, for each sequence type.
%   Short and long sequences pooled. Grey: early and late windows.
%
% FIGURE 3 - Corrective and adaptive responses
%   Panels: one per sequence type; F1 top row, F2 bottom row.
%   Corrective (within the perturbed trial):  Corr = late - early
%       Corr T2 on trial T2,  Corr T3 on trial T3
%   Adaptive (next trial, early window, relative to T1 of the same sequence):
%       Adapt T2 = early(T3) - early(T1)   (T3's first 100 ms precede any correction)
%       Adapt T3 = early(T4) - early(T1)   (T4 is the first unperturbed trial after)
%   All responses in % of perturbation: response / pertAmp x 100.
%   Each dot = one participant (mean over that participant's sequences of that type);
%   lines connect each participant's corrective and adaptive values.
%   * response differs from 0 (t-test, FDR). Mixed model for each response:
%   Response ~ FeedbackT2 * FeedbackT3 + (1|Subject).
%
% FIGURE 4 - First 100 ms of T1-T5, joined on one time axis
%   The early window (first 100 ms) of each trial placed one after another:
%   0-100 ms = T1, 100-200 ms = T2, 200-300 ms = T3, 300-400 ms = T4, 400-500 ms = T5.
%   dF1(t) (top) and dF2(t) (bottom), one line per sequence type.
%   Same participant means as Figure 2 (short and long pooled); mean +/- SEM across
%   participants, SEM = SD / sqrt(N). Segments are not joined across trials.
%
% FIGURE 5 - Early-window change across the sequence (T1-T5)
%   One point per trial position = mean dF over 0-100 ms (the Figure 4 segment averaged).
%   dF1 (top) and dF2 (bottom), signed (not a distance), one line per sequence type.
%   Average within each participant first, then mean +/- SEM across participants.
%   Short and long sequences pooled. Layout as Figure 1 (grey band, feedback key).
%
% FIGURE 6 - Early-window change relative to T1 (T1-T5)
%   As Figure 5, but T1 of the same sequence is subtracted from every trial:
%   value(Tn) = early(Tn) - early(T1), within each sequence, in Hz (T1 = 0 by definition).
%   T3 and T4 are the adaptive responses of Figure 3 in Hz (not % of perturbation).
%   Average within each participant first, then mean +/- SEM across participants.
%
% FIGURE 7 - Early-window change relative to T2 (T1-T5)
%   As Figure 6, but T2 of the same sequence is the reference:
%   value(Tn) = early(Tn) - early(T2), within each sequence, in Hz (T2 = 0 by definition).
%   T2's first 100 ms precede any perturbation heard and any feedback in the sequence, so
%   chance differences between conditions at T2 are removed.
%   T3 - T2: change after the T2 perturbation + T2 feedback.  T4 - T2: after both.
%
% FIGURE 8 - Effect of feedback on adaptation (change from T2)
%   Per sequence: early(T3) - early(T2) and early(T4) - early(T2), Hz (as Figure 7).
%   Left:  T3 - T2 split by the feedback on T2 (green vs red); lines pair each participant.
%   Right: T4 - T2 for each sequence type.
%   Dots = participants (mean over their sequences); boxes beside the dots.
%   Mixed models on single sequences:
%       T3 - T2 ~ FeedbackT2 + (1|Subject)              (T3 feedback comes after T3)
%       T4 - T2 ~ FeedbackT2 * FeedbackT3 + (1|Subject)
%   Opposing the perturbation = F1 below 0, F2 above 0.
%
% FIGURE 9 - Trial-to-trial change after green vs red feedback
%   Per sequence, early (0-100 ms) values in Hz:
%     Left:  T3 - T2, split by the feedback on T2 (green vs red)
%     Right: T4 - T3, split by the feedback on T3 (green vs red)
%   Each step is the change from the trial that received the feedback to the next trial.
%   Dots = participants (mean over their sequences); grey lines pair each participant.
%   Mixed models on single sequences:
%     T3 - T2 ~ FeedbackT2 + (1|Subject);   T4 - T3 ~ FeedbackT3 + (1|Subject)
%
% FIGURE 10 - Change after green vs red feedback, both feedback events pooled
%   Each sequence gives two feedback events: T2 (step T3 - T2) and T3 (step T4 - T3).
%   Both are pooled: ~144 green and ~144 red events per participant (before exclusions).
%   Dots = participants (mean over all their green or red events); lines pair them.
%   Mixed models on single events:
%     Response ~ Feedback + (1|Subject)          -> red - green (Hz)
%     Response ~ Feedback * Step + (1|Subject)   -> difference of the effect after T2 and T3
%
% FIGURE 11 - One measure on the e-a line (compensation, % of e-a distance)
%   F1 and F2 are combined into one number: the change along the participant's e->a line.
%   Comp = -(dF1*cos(theta) + dF2*sin(theta)) / eaDist x 100
%     dF1, dF2 = early-window (0-100 ms) change from baseline (Hz)
%     theta    = angle of the e->a line in F1-F2 space (pertAng in expDesign)
%     eaDist   = e-a distance in Hz (pertAmp in expDesign; the shift was 1.0 x eaDist)
%   Comp > 0: moved away from a (opposes the shift).  Comp < 0: moved toward a (follows it).
%   A: Comp relative to T2 at T1-T5 (Comp(Tn) - Comp(T2)), one line per sequence type.
%   B: T3 - T2 split by T2 feedback.  C: T4 - T3 split by T3 feedback.
%   D: both feedback events pooled (as Figure 10).
%   Dots = participants; grey lines pair each participant's green and red values.
%   Mixed models on single sequences/events (random intercept per participant):
%     B, C: Response ~ Feedback + (1|Subject);  D: also Response ~ Feedback * Step + (1|Subject)

clc; clear; close all;

%% Settings
% Data/<participant>/RLVAR_MainTask_Study4A5/Block<N>/  (expDesign.mat, extVowelData.mat)
dataDir    = fullfile(pwd, 'Data');
figDir     = fullfile(pwd, 'Figures');
taskName   = 'RLVAR_MainTask_Study4A5';
blockList  = 1:12;
seqTypes   = {'++','--','-+','+-'};     % feedback on T2 and T3 (+ green, - red)
seqLengths = [5 7];                     % short and long sequences

% participants: one sub-folder of dataDir per participant
d           = dir(dataDir);
subjectIDs  = {d([d.isdir] & ~startsWith({d.name}, '.')).name};
excludeSubs = {};                       % participants excluded from the analysis
subjectIDs  = setdiff(subjectIDs, excludeSubs, 'stable');

minFrames   = 5;      % minimum number of valid formant frames per vowel
reloadData  = true;   % false = reuse the saved trial table (TrialTable.mat)

if ~isfolder(figDir), mkdir(figDir); end

%% Load data
trialFile = fullfile(figDir, 'TrialTable.mat');

loadSaved = ~reloadData && isfile(trialFile);
if loadSaved
    load(trialFile, 'trialTable');
    loadSaved = ismember('FormantTrack', trialTable.Properties.VariableNames);
end
if ~loadSaved
    trialTable = table;
    for iSub = 1:numel(subjectIDs)
        for iBlk = blockList
            blockDir   = fullfile(dataDir, subjectIDs{iSub}, taskName, sprintf('Block%d', iBlk));
            designFile = dir(fullfile(blockDir, '*_expDesign.mat'));
            vowelFile  = fullfile(blockDir, 'extVowelData.mat');
            if isempty(designFile) || ~isfile(vowelFile)
                fprintf('%-6s Block%-2d  skipped\n', subjectIDs{iSub}, iBlk);
                continue
            end

            expDesign = load(fullfile(blockDir, designFile(1).name));
            expDesign = expDesign.expDesign;
            vowelData = load(vowelFile);
            vowelData = vowelData.VowelOnOff;

            fileNames = string(vowelData.FileNames(:));
            nTrials   = numel(fileNames);
            trialNum  = str2double(regexp(fileNames, '(?<=Tr_)\d+', 'match', 'once'));
            [hasDesign, designRow] = ismember(trialNum, expDesign.Trials);
            designRow(~hasDesign) = 1;

            seqLengthAll = zeros(height(expDesign), 1);
            for iSeq = unique(expDesign.seqNum)'
                inSeq = expDesign.seqNum == iSeq;
                seqLengthAll(inSeq) = max(expDesign.trialInSeq(inSeq));
            end

            if isfield(vowelData, 'BadTrial')
                badTrial = logical(vowelData.BadTrial(:));
            else
                badTrial = false(nTrials, 1);
            end
            vowelOnset  = vowelData.vowelOnset(:);
            vowelOffset = vowelData.vowelOffset(:);

            formantTrack = cell(nTrials, 1);
            for iTr = 1:nTrials
                if ~hasDesign(iTr) || isnan(vowelOnset(iTr)) || isnan(vowelOffset(iTr)), continue; end
                fmt = vowelData.fmtAudaptIn{iTr};
                if isempty(fmt)
                    trialData = load(fullfile(blockDir, fileNames(iTr)), 'data');
                    trialData = trialData.data;
                    fs  = trialData.params.sRate;
                    fmt = [mean(diff(trialData.intervals))/fs + double(trialData.intervals(:))/fs, trialData.fmts];
                end
                tFrame  = fmt(:,1);
                inVowel = tFrame >= vowelOnset(iTr) & tFrame <= vowelOffset(iTr);
                vowelFmt = fmt(inVowel, 2:3);
                vowelFmt(vowelFmt <= 0) = NaN;
                formantTrack{iTr} = [tFrame(inVowel) - vowelOnset(iTr), vowelFmt];
            end
            pertAmp = expDesign.pertAmp(find(expDesign.pertStatus == 1, 1));

            blockTable = table;
            blockTable.SubjectID     = repmat(string(subjectIDs{iSub}), nTrials, 1);
            blockTable.Block         = repmat(iBlk, nTrials, 1);
            blockTable.Trial         = trialNum;
            blockTable.Word          = string(expDesign.Words(designRow));
            blockTable.SeqNum        = expDesign.seqNum(designRow);
            blockTable.SeqType       = string(expDesign.seqType(designRow));
            blockTable.SeqLength     = seqLengthAll(designRow);
            blockTable.Position      = expDesign.trialInSeq(designRow);
            blockTable.Perturbed     = expDesign.pertStatus(designRow);
            blockTable.Feedback      = string(expDesign.fbType(designRow));
            blockTable.VowelOnset    = vowelOnset;
            blockTable.VowelOffset   = vowelOffset;
            blockTable.VowelDuration = vowelOffset - vowelOnset;
            blockTable.BadTrial      = badTrial;
            blockTable.PertAmp       = repmat(pertAmp, nTrials, 1);
            blockTable.FormantTrack  = formantTrack;
            blockTable = blockTable(hasDesign, :);

            trialTable = [trialTable; blockTable];
            fprintf('%-6s Block%-2d  %d trials\n', subjectIDs{iSub}, iBlk, height(blockTable));
        end
    end
    save(trialFile, 'trialTable', '-v7.3');
end

subjectList = unique(trialTable.SubjectID, 'stable');
nSubjects   = numel(subjectList);
fprintf('\nParticipants: %d\n', nSubjects);
missingIDs = setdiff(string(subjectIDs), subjectList);
if ~isempty(missingIDs), fprintf('Missing: %s\n', strjoin(missingIDs, ', ')); end

%% Formant change from baseline
timeGrid   = (0:0.001:0.400)';
nGrid      = numel(timeGrid);
normGrid   = linspace(0, 1, 100)';
minVowel   = 0.400;
earlyIdx   = timeGrid < 0.100;
lateIdx    = timeGrid >= 0.300;

nAll        = height(trialTable);
hasTrack    = ~cellfun(@isempty, trialTable.FormantTrack);
isUsable    = hasTrack & ~trialTable.BadTrial & trialTable.VowelDuration >= minVowel;
isBaseline  = isUsable & trialTable.Perturbed == 0 & trialTable.Position ~= 4;
subjWordID  = findgroups(trialTable.SubjectID, trialTable.Word);
nSubjWord   = max(subjWordID);

normTrack = nan(100, 2, nAll);
for iTr = find(isBaseline)'
    track = trialTable.FormantTrack{iTr};
    track = track(all(isfinite(track), 2), :);
    if size(track, 1) < minFrames, continue; end
    tNorm = track(:,1) / trialTable.VowelDuration(iTr);
    [tNorm, keep] = unique(tNorm);
    normTrack(:,:,iTr) = fillmissing(interp1(tNorm, track(keep,2:3), normGrid, 'linear'), 'nearest');
end

baselineTrack = nan(100, 2, nSubjWord);
for iGrp = 1:nSubjWord
    baselineTrack(:,:,iGrp) = mean(normTrack(:,:,subjWordID == iGrp & isBaseline), 3, 'omitmissing');
end

changeF1 = nan(nAll, nGrid);
changeF2 = nan(nAll, nGrid);
for iTr = find(isUsable)'
    track = trialTable.FormantTrack{iTr};
    track = track(all(isfinite(track), 2), :);
    if size(track, 1) < minFrames, continue; end
    [tTrial, keep] = unique(track(:,1));
    tNorm      = min(tTrial / trialTable.VowelDuration(iTr), 1);
    baseFrames = interp1(normGrid, baselineTrack(:,:,subjWordID(iTr)), tNorm, 'linear', 'extrap');
    deltaFrames = track(keep,2:3) - baseFrames;
    deltaGrid  = fillmissing(interp1(tTrial, deltaFrames, timeGrid, 'linear'), 'nearest');
    changeF1(iTr,:) = deltaGrid(:,1)';
    changeF2(iTr,:) = deltaGrid(:,2)';
end

trialTable.F1ChangeEarly = mean(changeF1(:, earlyIdx), 2);
trialTable.F2ChangeEarly = mean(changeF2(:, earlyIdx), 2);
trialTable.F1ChangeLate  = mean(changeF1(:, lateIdx),  2);
trialTable.F2ChangeLate  = mean(changeF2(:, lateIdx),  2);

trialTable.DistEarly = hypot(trialTable.F1ChangeEarly, trialTable.F2ChangeEarly);
trialTable.DistLate  = hypot(trialTable.F1ChangeLate,  trialTable.F2ChangeLate);

seqID     = findgroups(trialTable.SubjectID, trialTable.Block, trialTable.SeqNum);
t1EarlyF1 = nan(nAll, 1);
t1EarlyF2 = nan(nAll, 1);
for iSeq = 1:max(seqID)
    inSeq = find(seqID == iSeq);
    rowT1 = inSeq(trialTable.Position(inSeq) == 1);
    if isempty(rowT1), continue; end
    t1EarlyF1(inSeq) = trialTable.F1ChangeEarly(rowT1(1));
    t1EarlyF2(inSeq) = trialTable.F2ChangeEarly(rowT1(1));
end

trialTable.F1Corrective = (trialTable.F1ChangeLate  - trialTable.F1ChangeEarly) ./ trialTable.PertAmp * 100;
trialTable.F2Corrective = (trialTable.F2ChangeLate  - trialTable.F2ChangeEarly) ./ trialTable.PertAmp * 100;
trialTable.F1Adaptive   = (trialTable.F1ChangeEarly - t1EarlyF1) ./ trialTable.PertAmp * 100;
trialTable.F2Adaptive   = (trialTable.F2ChangeEarly - t1EarlyF2) ./ trialTable.PertAmp * 100;

trialTable.FeedbackT2 = extractBetween(trialTable.SeqType, 1, 1);
trialTable.FeedbackT3 = extractBetween(trialTable.SeqType, 2, 2);

fprintf('Formant change: %d of %d trials usable (vowel >= 400 ms, not bad)\n', ...
    sum(~isnan(trialTable.F1ChangeEarly)), nAll);

%% Figure 1 - Distance from baseline across the sequence
% Distance from the baseline formant track at each trial position, for each sequence type
% (mean +/- SEM across participants). Rows: early (0-100 ms) and late (300-400 ms) window.
% Columns: short and long sequences. Shaded: perturbed trials (T2, T3).
% Circles below show the feedback each sequence type received on each trial.

nTypes   = numel(seqTypes);
maxPos   = max(seqLengths);
subjDist = nan(nSubjects, nTypes, maxPos, numel(seqLengths), 2);

for iSub = 1:nSubjects
    isSub = trialTable.SubjectID == subjectList(iSub);
    for iLen = 1:numel(seqLengths)
        for iType = 1:nTypes
            isCond = isSub & trialTable.SeqLength == seqLengths(iLen) & trialTable.SeqType == seqTypes{iType};
            for iPos = 1:seqLengths(iLen)
                isCell = isCond & trialTable.Position == iPos;
                subjDist(iSub, iType, iPos, iLen, 1) = mean(trialTable.DistEarly(isCell), 'omitmissing');
                subjDist(iSub, iType, iPos, iLen, 2) = mean(trialTable.DistLate(isCell),  'omitmissing');
            end
        end
    end
end

groupMean = reshape(mean(subjDist, 1, 'omitmissing'), nTypes, maxPos, numel(seqLengths), 2);
groupSEM  = reshape(std(subjDist, 0, 1, 'omitmissing') ./ sqrt(sum(~isnan(subjDist), 1)), ...
                    nTypes, maxPos, numel(seqLengths), 2);

lineColors = [60 141 47; 162 20 47; 217 83 25; 0 114 189] / 255;
fbGreen    = [60 141 47] / 255;
fbRed      = [162 20 47] / 255;
fbNone     = [0.50 0.50 0.50];
bandColor  = [0.92 0.92 0.94];
markerList = {'o','o','o','o'};
xJitter    = [-0.12 -0.04 0.04 0.12];
fbPattern  = {'NGGNNNN', 'NRRNNNN', 'NRGNNNN', 'NGRNNNN'};
arrowChr   = char(8594);
minusChr   = char(8722);
typeLabels = {['++   green ' arrowChr ' green'], [minusChr minusChr '   red ' arrowChr ' red'], ...
              [minusChr '+   red ' arrowChr ' green'], ['+' minusChr '   green ' arrowChr ' red']};
rowLabels  = {['Early  (0' char(8211) '100 ms)'], ['Late  (300' char(8211) '400 ms)']};
colTitles  = {'Short sequences', 'Long sequences'};
panelTags  = {'A','B'; 'C','D'};
yLimits    = [5*floor(min(groupMean(:) - groupSEM(:))/5), 5*ceil(max(groupMean(:) + groupSEM(:))/5)];

unitWidth = 1.15;  leftMargin = 4.0;  colGap = 1.1;  rightMargin = 0.5;
axHeight  = 5.4;   yBottomRow = 3.6;  yTopRow = yBottomRow + axHeight + 1.0;
keyY      = 0.35;  keyHeight  = 1.55;
figWidth  = leftMargin + sum(seqLengths)*unitWidth + colGap*(numel(seqLengths)-1) + rightMargin;
figHeight = yTopRow + axHeight + 2.0;

fig1 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 figWidth figHeight]);
drawnow;  fig1.Position = [2 2 figWidth figHeight];
set(fig1, 'DefaultAxesFontName','Arial', 'DefaultTextFontName','Arial');
annotation(fig1, 'textbox', [0 (figHeight-1.1)/figHeight 1 0.9/figHeight], 'String','Distance from baseline', ...
    'EdgeColor','none', 'HorizontalAlignment','center', 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');

xStart = leftMargin;
for iLen = 1:numel(seqLengths)
    nPos    = seqLengths(iLen);
    axWidth = nPos * unitWidth;

    for iWin = 1:2
        if iWin == 1, yPos = yTopRow; else, yPos = yBottomRow; end
        ax = axes(fig1, 'Units','centimeters', 'Position',[xStart yPos axWidth axHeight]);
        hold(ax, 'on');
        patch(ax, [1.5 3.5 3.5 1.5], [yLimits(1) yLimits(1) yLimits(2) yLimits(2)], bandColor, 'EdgeColor','none');

        for iType = 1:nTypes
            xVal = (1:nPos) + xJitter(iType);
            mVal = groupMean(iType, 1:nPos, iLen, iWin);
            sVal = groupSEM(iType, 1:nPos, iLen, iWin);
            plot(ax, xVal, mVal, '-', 'Color',lineColors(iType,:), 'LineWidth',1.8);
            errorbar(ax, xVal, mVal, sVal, 'LineStyle','none', 'Color',lineColors(iType,:), 'LineWidth',1.1, 'CapSize',0);
            plot(ax, xVal, mVal, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
                'MarkerEdgeColor','w', 'LineWidth',0.8);
        end

        set(ax, 'XLim',[0.5 nPos+0.5], 'XTick',1:nPos, 'YLim',yLimits, 'YTick',yLimits(1):5:yLimits(2), ...
            'FontSize',9, 'TickDir','out', 'TickLength',[0.02 0.02], 'LineWidth',0.8, 'Box','off', ...
            'XColor',[0.15 0.15 0.15], 'YColor',[0.15 0.15 0.15], 'Layer','top');
        ax.YGrid = 'on';  ax.GridColor = [0.88 0.88 0.88];  ax.GridAlpha = 1;

        if iWin == 1
            ax.XTickLabel = {};
            title(ax, colTitles{iLen}, 'FontSize',11, 'FontWeight','bold', 'Interpreter','none');
        else
            ax.XTickLabel = compose('T%d', 1:nPos);
            xlabel(ax, 'Trial position in sequence', 'FontSize',10, 'Interpreter','none');
        end

        if iLen == 1
            ylabel(ax, 'Distance from baseline (Hz)', 'FontSize',10, 'Interpreter','none');
            rowText = text(ax, 0, 0, rowLabels{iWin}, 'Rotation',90, 'FontSize',10, 'FontWeight','bold', ...
                'HorizontalAlignment','center', 'VerticalAlignment','middle', 'Interpreter','none');
            rowText.Units = 'centimeters';  rowText.Position = [-2.0 axHeight/2 0];
            tagX = -2.2;
        else
            tagX = -0.9;
        end
        tagText = text(ax, 0, 0, panelTags{iLen, iWin}, 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');
        tagText.Units = 'centimeters';  tagText.Position = [tagX axHeight+0.35 0];
    end

    axKey = axes(fig1, 'Units','centimeters', 'Position',[xStart keyY axWidth keyHeight]);
    hold(axKey, 'on');
    set(axKey, 'XLim',[0.5 nPos+0.5], 'YLim',[0.4 4.6], 'Visible','off');
    patch(axKey, [1.5 3.5 3.5 1.5], [0.4 0.4 4.6 4.6], bandColor, 'EdgeColor','none');
    for iType = 1:nTypes
        yRow = 5 - iType;
        for iPos = 1:nPos
            switch fbPattern{iType}(iPos)
                case 'G'
                    plot(axKey, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbGreen, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
                case 'R'
                    plot(axKey, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbRed, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
                otherwise
                    plot(axKey, iPos, yRow, 'o', 'MarkerSize',6, 'MarkerFaceColor','w', 'MarkerEdgeColor',fbNone, 'LineWidth',0.8);
            end
        end
        if iLen == 1
            plot(axKey, [-0.55 0.05], [yRow yRow], '-', 'Color',lineColors(iType,:), 'LineWidth',1.8, 'Clipping','off');
            plot(axKey, -0.25, yRow, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
                'MarkerEdgeColor','w', 'Clipping','off');
            text(axKey, -0.75, yRow, typeLabels{iType}, 'HorizontalAlignment','right', 'FontSize',8.5, 'Interpreter','none');
        end
    end

    xStart = xStart + axWidth + colGap;
end

exportgraphics(fig1, fullfile(figDir, 'Figure1_DistanceFromBaseline.png'), 'Resolution', 300);
exportgraphics(fig1, fullfile(figDir, 'Figure1_DistanceFromBaseline.pdf'), 'ContentType', 'vector');

%% Figure 2 - F1 and F2 change across the vowel
% Change from the baseline track (Hz) over the first 400 ms of the vowel, separately for
% F1 (top) and F2 (bottom), at trial positions T1 to T5, for each sequence type
% (mean +/- SEM across participants; short and long sequences pooled).
% Shaded: early (0-100 ms) and late (300-400 ms) windows.
% The shift raises F1 and lowers F2: F1 below 0 and F2 above 0 oppose the perturbation.

posShow     = 1:5;
nPosShow    = numel(posShow);
timeMs      = timeGrid' * 1000;
changeAll   = {changeF1, changeF2};
subjCurve   = nan(nSubjects, nTypes, nPosShow, nGrid, 2);

for iSub = 1:nSubjects
    isSub = trialTable.SubjectID == subjectList(iSub);
    for iType = 1:nTypes
        isType = isSub & trialTable.SeqType == seqTypes{iType};
        for iPos = 1:nPosShow
            isCell = isType & trialTable.Position == posShow(iPos);
            for iFmt = 1:2
                subjCurve(iSub, iType, iPos, :, iFmt) = mean(changeAll{iFmt}(isCell,:), 1, 'omitmissing');
            end
        end
    end
end

curveMean = reshape(mean(subjCurve, 1, 'omitmissing'), nTypes, nPosShow, nGrid, 2);
curveSEM  = reshape(std(subjCurve, 0, 1, 'omitmissing') ./ sqrt(sum(~isnan(subjCurve), 1)), ...
                    nTypes, nPosShow, nGrid, 2);

posTitles  = {'T1', 'T2  (perturbed)', 'T3  (perturbed)', 'T4', 'T5'};
fmtLabels  = {[char(916) 'F1 (Hz)'], [char(916) 'F2 (Hz)']};
winColor   = [0.93 0.93 0.95];
curveLimit = nan(2, 2);
for iFmt = 1:2
    lowVal  = min(curveMean(:,:,:,iFmt) - curveSEM(:,:,:,iFmt), [], 'all');
    highVal = max(curveMean(:,:,:,iFmt) + curveSEM(:,:,:,iFmt), [], 'all');
    curveLimit(iFmt,:) = [5*floor(min(lowVal, 0)/5), 5*ceil(max(highVal, 0)/5)];
end

fig2 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 30 15]);
drawnow;  fig2.Position = [2 2 30 15];
layout2 = tiledlayout(fig2, 2, nPosShow, 'TileSpacing','compact', 'Padding','compact');
title(layout2, 'Formant change across the vowel', 'FontName','Arial', 'FontSize',14, 'FontWeight','bold');
xlabel(layout2, 'Time from vowel onset (ms)', 'FontName','Arial', 'FontSize',11);

typeHandles = gobjects(1, nTypes);
for iFmt = 1:2
    yLim2 = curveLimit(iFmt,:);
    for iPos = 1:nPosShow
        ax = nexttile(layout2);
        hold(ax, 'on');
        patch(ax, [0 100 100 0],     [yLim2(1) yLim2(1) yLim2(2) yLim2(2)], winColor, 'EdgeColor','none');
        patch(ax, [300 400 400 300], [yLim2(1) yLim2(1) yLim2(2) yLim2(2)], winColor, 'EdgeColor','none');
        plot(ax, [0 400], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
        for iType = 1:nTypes
            mCurve = reshape(curveMean(iType, iPos, :, iFmt), 1, []);
            sCurve = reshape(curveSEM(iType, iPos, :, iFmt), 1, []);
            fill(ax, [timeMs fliplr(timeMs)], [mCurve+sCurve fliplr(mCurve-sCurve)], lineColors(iType,:), ...
                'FaceAlpha',0.15, 'EdgeColor','none');
            typeHandles(iType) = plot(ax, timeMs, mCurve, '-', 'Color',lineColors(iType,:), 'LineWidth',1.8);
        end
        set(ax, 'XLim',[0 400], 'XTick',0:100:400, 'YLim',yLim2, 'FontName','Arial', 'FontSize',9, ...
            'TickDir','out', 'LineWidth',0.8, 'Box','off', 'Layer','top');
        if iFmt == 1
            title(ax, posTitles{iPos}, 'FontSize',11, 'FontWeight','bold');
            ax.XTickLabel = {};
        end
        if iPos == 1
            ylabel(ax, fmtLabels{iFmt}, 'FontSize',11);
        else
            ax.YTickLabel = {};
        end
    end
end

legend2 = legend(typeHandles, typeLabels, 'Orientation','horizontal', 'Box','off', ...
    'FontName','Arial', 'FontSize',10);
legend2.Layout.Tile = 'south';

exportgraphics(fig2, fullfile(figDir, 'Figure2_FormantChange.png'), 'Resolution', 300);
exportgraphics(fig2, fullfile(figDir, 'Figure2_FormantChange.pdf'), 'ContentType', 'vector');

%% Figure 3 - Corrective and adaptive responses by sequence type
% One panel per sequence type (F1 top, F2 bottom), % of perturbation. Left pair: corrective
% response on T2 and the adaptive response after it (T3 - T1). Right pair: corrective response
% on T3 and the adaptive response after it (T4 - T1). Dots: participants (lines connect each
% participant's corrective and adaptive values); boxes beside the dots.
% * differs from 0 (t-test, FDR over 32 tests). Mixed models
% (Response ~ FeedbackT2 * FeedbackT3 + (1|Subject)) are printed and saved.

formantNames = {'F1', 'F2'};
respLabels   = {'Corrective T2', 'Adaptive T2', 'Corrective T3', 'Adaptive T3'};
respSource   = {'Corrective', 'Adaptive', 'Corrective', 'Adaptive'};
respTrialPos = [2 3 3 4];
nResp        = numel(respLabels);
dotX         = [1 2 4 5];
boxX         = [0.45 2.55 3.45 5.55];

isSeqStart = trialTable.Position == 1;
seqTable   = trialTable(isSeqStart, {'SubjectID','Block','SeqNum','SeqType','FeedbackT2','FeedbackT3'});
seqKey     = seqID(isSeqStart);
nSeq       = height(seqTable);
seqResp    = nan(nSeq, nResp, 2);

for iSeq = 1:nSeq
    inSeq = seqID == seqKey(iSeq);
    for iFmt = 1:2
        for iResp = 1:nResp
            respValues = trialTable.([formantNames{iFmt} respSource{iResp}]);
            seqResp(iSeq, iResp, iFmt) = mean(respValues(inSeq & trialTable.Position == respTrialPos(iResp)), 'omitmissing');
        end
    end
end

subjResp = nan(nSubjects, nTypes, nResp, 2);
for iSub = 1:nSubjects
    for iType = 1:nTypes
        isCell = seqTable.SubjectID == subjectList(iSub) & seqTable.SeqType == seqTypes{iType};
        subjResp(iSub, iType, :, :) = mean(seqResp(isCell, :, :), 1, 'omitmissing');
    end
end

pZero = nan(nTypes, nResp, 2);
tZero = nan(nTypes, nResp, 2);
for iFmt = 1:2
    for iType = 1:nTypes
        for iResp = 1:nResp
            [~, pZero(iType,iResp,iFmt), ~, tStats] = ttest(subjResp(:, iType, iResp, iFmt));
            tZero(iType,iResp,iFmt) = tStats.tstat;
        end
    end
end
[pSorted, pOrder] = sort(pZero(:));
nTests  = numel(pSorted);
qSorted = min(1, cummin(pSorted .* nTests ./ (1:nTests)', 'reverse'));
qZero   = nan(size(pZero));
qZero(pOrder) = qSorted;

zeroStats = table;
for iFmt = 1:2
    for iType = 1:nTypes
        for iResp = 1:nResp
            respVals  = subjResp(:, iType, iResp, iFmt);
            zeroStats = [zeroStats; table(string(formantNames{iFmt}), string(seqTypes{iType}), ...
                string(respLabels{iResp}), mean(respVals, 'omitmissing'), ...
                std(respVals, 'omitmissing') / sqrt(sum(~isnan(respVals))), ...
                tZero(iType,iResp,iFmt), pZero(iType,iResp,iFmt), qZero(iType,iResp,iFmt), ...
                'VariableNames', {'Formant','SeqType','Response','MeanPct','SEMPct','t','p','q'})];
        end
    end
end

modelStats = table;
for iFmt = 1:2
    for iResp = 1:nResp
        modelData = table(seqResp(:, iResp, iFmt), categorical(seqTable.SubjectID), ...
            categorical(seqTable.FeedbackT2), categorical(seqTable.FeedbackT3), ...
            'VariableNames', {'Response','Subject','FeedbackT2','FeedbackT3'});
        modelData  = modelData(~isnan(modelData.Response), :);
        mixedModel = fitlme(modelData, 'Response ~ FeedbackT2*FeedbackT3 + (1|Subject)');
        anovaOut   = anova(mixedModel, 'DFMethod', 'satterthwaite');
        nTerms     = numel(anovaOut.Term);
        modelStats = [modelStats; table(repmat(string(formantNames{iFmt}), nTerms, 1), ...
            repmat(string(respLabels{iResp}), nTerms, 1), string(anovaOut.Term), ...
            anovaOut.FStat, anovaOut.DF1, anovaOut.DF2, anovaOut.pValue, ...
            'VariableNames', {'Formant','Response','Term','F','DF1','DF2','p'})];
    end
end

disp(zeroStats);
disp(modelStats);
writetable(zeroStats,  fullfile(figDir, 'Figure3_VsZero.csv'));
writetable(modelStats, fullfile(figDir, 'Figure3_MixedModels.csv'));

typeTitles = {['Green ' char(8594) ' Green'], ['Red ' char(8594) ' Red'], ...
              ['Red ' char(8594) ' Green'],   ['Green ' char(8594) ' Red']};
panelTag3  = 'ABCDEFGH';

fig3 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 32 17]);
drawnow;  fig3.Position = [2 2 32 17];
layout3 = tiledlayout(fig3, 2, nTypes, 'TileSpacing','compact', 'Padding','compact');
title(layout3, 'Corrective and adaptive responses', 'FontName','Arial', 'FontSize',14, 'FontWeight','bold');

for iFmt = 1:2
    respLim = 1.20 * max(abs(subjResp(:,:,:,iFmt)), [], 'all', 'omitmissing');
    for iType = 1:nTypes
        ax = nexttile(layout3);
        hold(ax, 'on');
        typeColor = lineColors(iType, :);
        plot(ax, [0 6], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
        plot(ax, [3 3], [-respLim respLim], ':', 'Color',[0.7 0.7 0.7], 'LineWidth',0.8);

        for iPair = 1:2
            iCorr  = 2*iPair - 1;
            iAdapt = 2*iPair;
            plot(ax, dotX([iCorr iAdapt])', [subjResp(:, iType, iCorr, iFmt)'; subjResp(:, iType, iAdapt, iFmt)'], ...
                '-', 'Color',[typeColor 0.35], 'LineWidth',0.8);
        end

        for iResp = 1:nResp
            respVals = subjResp(:, iType, iResp, iFmt);
            if mod(iResp, 2) == 1
                faceAlpha = 0.35;
                scatter(ax, dotX(iResp) * ones(size(respVals)), respVals, 26, typeColor, 'filled', ...
                    'MarkerEdgeColor','w', 'LineWidth',0.5);
            else
                faceAlpha = 0.10;
                scatter(ax, dotX(iResp) * ones(size(respVals)), respVals, 26, typeColor, ...
                    'MarkerFaceColor','w', 'LineWidth',1.2);
            end
            boxchart(ax, boxX(iResp) * ones(size(respVals)), respVals, 'BoxFaceColor',typeColor, ...
                'BoxFaceAlpha',faceAlpha, 'WhiskerLineColor',typeColor, 'MarkerStyle','none', ...
                'BoxWidth',0.45, 'LineWidth',1.2);

            qVal = qZero(iType, iResp, iFmt);
            if qVal < .001, starText = '***'; elseif qVal < .01, starText = '**'; elseif qVal < .05, starText = '*'; else, starText = ''; end
            text(ax, dotX(iResp), 0.86*respLim, starText, 'HorizontalAlignment','center', ...
                'FontSize',14, 'FontWeight','bold');
        end

        text(ax, 1.5, 0.98*respLim, 'T2', 'HorizontalAlignment','center', 'VerticalAlignment','top', ...
            'FontSize',11, 'FontWeight','bold');
        text(ax, 4.5, 0.98*respLim, 'T3', 'HorizontalAlignment','center', 'VerticalAlignment','top', ...
            'FontSize',11, 'FontWeight','bold');

        set(ax, 'XLim',[0 6], 'XTick',dotX, 'XTickLabel',{'Corr.','Adapt.','Corr.','Adapt.'}, ...
            'YLim',[-respLim respLim], 'FontName','Arial', 'FontSize',10, 'TickDir','out', ...
            'LineWidth',0.8, 'Box','off');
        if iFmt == 1
            title(ax, typeTitles{iType}, 'FontSize',12, 'FontWeight','bold');
        end
        if iType == 1
            ylabel(ax, [formantNames{iFmt} ' response (% of perturbation)'], 'FontSize',11);
        else
            ax.YTickLabel = {};
        end
        text(ax, -0.10, 1.07, panelTag3((iFmt-1)*nTypes + iType), 'Units','normalized', ...
            'FontSize',14, 'FontWeight','bold');
    end
end

exportgraphics(fig3, fullfile(figDir, 'Figure3_CorrectiveAdaptive.png'), 'Resolution', 300);
exportgraphics(fig3, fullfile(figDir, 'Figure3_CorrectiveAdaptive.pdf'), 'ContentType', 'vector');

%% Figure 4 - First 100 ms of T1-T5, joined on one time axis
% The early window (first 100 ms) of each trial T1-T5, placed one after another:
% 0-100 ms = T1, 100-200 ms = T2, 200-300 ms = T3, 300-400 ms = T4, 400-500 ms = T5.
% dF1 (top) and dF2 (bottom) for each sequence type, mean +/- SEM across participants
% (SEM = SD / sqrt(N)). Uses the same participant means as Figure 2 (short and long pooled).
% Shaded: perturbed trials (T2, T3). Dotted lines: trial boundaries. Each 100 ms segment is a
% separate trial, so the lines are not joined across trials.

segWidth  = 100;                                  % ms per trial segment
earlyMs   = timeMs(earlyIdx);                     % 0-99 ms
earlyMean = curveMean(:, :, earlyIdx, :);         % type x position x time x formant
earlySEM  = curveSEM(:, :, earlyIdx, :);
xEnd      = segWidth * nPosShow;

earlyLimit = nan(2, 2);
for iFmt = 1:2
    lowVal  = min(earlyMean(:,:,:,iFmt) - earlySEM(:,:,:,iFmt), [], 'all');
    highVal = max(earlyMean(:,:,:,iFmt) + earlySEM(:,:,:,iFmt), [], 'all');
    earlyLimit(iFmt,:) = [5*floor(min(lowVal, 0)/5), 5*ceil(max(highVal, 0)/5)];
end

fig4 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 24 15]);
drawnow;  fig4.Position = [2 2 24 15];
layout4 = tiledlayout(fig4, 2, 1, 'TileSpacing','compact', 'Padding','compact');
title(layout4, 'First 100 ms of each trial', 'FontName','Arial', 'FontSize',14, 'FontWeight','bold');
xlabel(layout4, 'Trial position in sequence (first 100 ms of each trial)', 'FontName','Arial', 'FontSize',11);

typeHandles4 = gobjects(1, nTypes);
for iFmt = 1:2
    yLim4 = earlyLimit(iFmt,:);
    ax = nexttile(layout4);
    hold(ax, 'on');
    patch(ax, [segWidth 3*segWidth 3*segWidth segWidth], [yLim4(1) yLim4(1) yLim4(2) yLim4(2)], ...
        bandColor, 'EdgeColor','none');
    for iBound = 1:nPosShow-1
        plot(ax, segWidth*[iBound iBound], yLim4, ':', 'Color',[0.60 0.60 0.60], 'LineWidth',0.8);
    end
    plot(ax, [0 xEnd], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);

    for iType = 1:nTypes
        for iPos = 1:nPosShow
            xSeg = earlyMs + segWidth*(iPos-1);
            mSeg = reshape(earlyMean(iType, iPos, :, iFmt), 1, []);
            sSeg = reshape(earlySEM(iType, iPos, :, iFmt), 1, []);
            fill(ax, [xSeg fliplr(xSeg)], [mSeg+sSeg fliplr(mSeg-sSeg)], lineColors(iType,:), ...
                'FaceAlpha',0.15, 'EdgeColor','none');
            typeHandles4(iType) = plot(ax, xSeg, mSeg, '-', 'Color',lineColors(iType,:), 'LineWidth',1.8);
        end
    end

    set(ax, 'XLim',[0 xEnd], 'XTick',segWidth*((1:nPosShow) - 0.5), 'XTickLabel',posTitles, ...
        'YLim',yLim4, 'FontName','Arial', 'FontSize',10, 'TickDir','out', 'TickLength',[0 0], ...
        'LineWidth',0.8, 'Box','off', 'Layer','top');
    if iFmt == 1, ax.XTickLabel = {}; end
    ylabel(ax, fmtLabels{iFmt}, 'FontSize',11);
    text(ax, -0.07, 1.04, char('A' + iFmt - 1), 'Units','normalized', 'FontSize',14, 'FontWeight','bold');
end

legend4 = legend(typeHandles4, typeLabels, 'Orientation','horizontal', 'Box','off', ...
    'FontName','Arial', 'FontSize',10);
legend4.Layout.Tile = 'south';

fprintf('Figure 4: participants per point (min-max): %d-%d\n', ...
    min(sum(~isnan(subjCurve(:,:,:,earlyIdx,:)), 1), [], 'all'), ...
    max(sum(~isnan(subjCurve(:,:,:,earlyIdx,:)), 1), [], 'all'));

exportgraphics(fig4, fullfile(figDir, 'Figure4_First100ms.png'), 'Resolution', 300);
exportgraphics(fig4, fullfile(figDir, 'Figure4_First100ms.pdf'), 'ContentType', 'vector');

%% Figure 5 - Early-window change across the sequence (T1-T5)
% Each point = mean change from baseline over the first 100 ms of the vowel (one value per
% trial position), for F1 (top) and F2 (bottom). Signed values, so the direction is kept:
% the shift raises F1 and lowers F2, so F1 below 0 and F2 above 0 oppose it.
% Average within each participant (all sequences of that type, short and long pooled),
% then mean +/- SEM across participants (SEM = SD / sqrt(N)).
% Shaded: perturbed trials (T2, T3). Circles below show the feedback on each trial.

% participant values: mean of the Figure 2 / Figure 4 curves over 0-100 ms
subjEarly   = reshape(mean(subjCurve(:,:,:,earlyIdx,:), 4, 'omitmissing'), nSubjects, nTypes, nPosShow, 2);
nEarlySubj  = sum(~isnan(subjEarly), 1);
earlyPtMean = reshape(mean(subjEarly, 1, 'omitmissing'), nTypes, nPosShow, 2);
earlyPtSEM  = reshape(std(subjEarly, 0, 1, 'omitmissing') ./ sqrt(nEarlySubj), nTypes, nPosShow, 2);

fmtLabels5 = {[char(916) 'F1, 0' char(8211) '100 ms (Hz)'], [char(916) 'F2, 0' char(8211) '100 ms (Hz)']};
earlyPtLim = nan(2, 2);
for iFmt = 1:2
    lowVal  = min(earlyPtMean(:,:,iFmt) - earlyPtSEM(:,:,iFmt), [], 'all');
    highVal = max(earlyPtMean(:,:,iFmt) + earlyPtSEM(:,:,iFmt), [], 'all');
    earlyPtLim(iFmt,:) = [2*floor(min(lowVal, 0)/2), 2*ceil(max(highVal, 0)/2)];
end

unitWidth5 = 2.0;  leftMargin5 = 5.0;  rightMargin5 = 0.6;
axWidth5   = nPosShow * unitWidth5;
axHeight5  = 5.0;  yBottom5 = 3.6;  yTop5 = yBottom5 + axHeight5 + 0.8;
figWidth5  = leftMargin5 + axWidth5 + rightMargin5;
figHeight5 = yTop5 + axHeight5 + 1.6;

fig5 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 figWidth5 figHeight5]);
drawnow;  fig5.Position = [2 2 figWidth5 figHeight5];
set(fig5, 'DefaultAxesFontName','Arial', 'DefaultTextFontName','Arial');
annotation(fig5, 'textbox', [0 (figHeight5-1.1)/figHeight5 1 0.9/figHeight5], ...
    'String',['Formant change in the first 100 ms (T1' char(8211) 'T5)'], 'EdgeColor','none', ...
    'HorizontalAlignment','center', 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');

for iFmt = 1:2
    if iFmt == 1, yPos = yTop5; else, yPos = yBottom5; end
    yLim5 = earlyPtLim(iFmt,:);
    ax = axes(fig5, 'Units','centimeters', 'Position',[leftMargin5 yPos axWidth5 axHeight5]);
    hold(ax, 'on');
    patch(ax, [1.5 3.5 3.5 1.5], [yLim5(1) yLim5(1) yLim5(2) yLim5(2)], bandColor, 'EdgeColor','none');
    plot(ax, [0.5 nPosShow+0.5], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);

    for iType = 1:nTypes
        xVal = (1:nPosShow) + xJitter(iType);
        mVal = earlyPtMean(iType, :, iFmt);
        sVal = earlyPtSEM(iType, :, iFmt);
        plot(ax, xVal, mVal, '-', 'Color',lineColors(iType,:), 'LineWidth',1.8);
        errorbar(ax, xVal, mVal, sVal, 'LineStyle','none', 'Color',lineColors(iType,:), 'LineWidth',1.1, 'CapSize',0);
        plot(ax, xVal, mVal, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
            'MarkerEdgeColor','w', 'LineWidth',0.8);
    end

    set(ax, 'XLim',[0.5 nPosShow+0.5], 'XTick',1:nPosShow, 'YLim',yLim5, ...
        'FontSize',9, 'TickDir','out', 'TickLength',[0.02 0.02], 'LineWidth',0.8, 'Box','off', ...
        'XColor',[0.15 0.15 0.15], 'YColor',[0.15 0.15 0.15], 'Layer','top');
    ax.YGrid = 'on';  ax.GridColor = [0.88 0.88 0.88];  ax.GridAlpha = 1;
    if iFmt == 1
        ax.XTickLabel = {};
    else
        ax.XTickLabel = compose('T%d', 1:nPosShow);
        xlabel(ax, 'Trial position in sequence', 'FontSize',10, 'Interpreter','none');
    end
    ylabel(ax, fmtLabels5{iFmt}, 'FontSize',10);
    tagText = text(ax, 0, 0, char('A' + iFmt - 1), 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');
    tagText.Units = 'centimeters';  tagText.Position = [-1.6 axHeight5+0.35 0];
end

% feedback key (same as Figure 1)
axKey5 = axes(fig5, 'Units','centimeters', 'Position',[leftMargin5 keyY axWidth5 keyHeight]);
hold(axKey5, 'on');
set(axKey5, 'XLim',[0.5 nPosShow+0.5], 'YLim',[0.4 4.6], 'Visible','off');
patch(axKey5, [1.5 3.5 3.5 1.5], [0.4 0.4 4.6 4.6], bandColor, 'EdgeColor','none');
for iType = 1:nTypes
    yRow = 5 - iType;
    for iPos = 1:nPosShow
        switch fbPattern{iType}(iPos)
            case 'G'
                plot(axKey5, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbGreen, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
            case 'R'
                plot(axKey5, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbRed, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
            otherwise
                plot(axKey5, iPos, yRow, 'o', 'MarkerSize',6, 'MarkerFaceColor','w', 'MarkerEdgeColor',fbNone, 'LineWidth',0.8);
        end
    end
    plot(axKey5, [-0.45 0.05], [yRow yRow], '-', 'Color',lineColors(iType,:), 'LineWidth',1.8, 'Clipping','off');
    plot(axKey5, -0.20, yRow, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
        'MarkerEdgeColor','w', 'Clipping','off');
    text(axKey5, -0.60, yRow, typeLabels{iType}, 'HorizontalAlignment','right', 'FontSize',8.5, 'Interpreter','none');
end

fprintf('Figure 5: participants per point (min-max): %d-%d\n', min(nEarlySubj(:)), max(nEarlySubj(:)));

exportgraphics(fig5, fullfile(figDir, 'Figure5_EarlyAcrossSequence.png'), 'Resolution', 300);
exportgraphics(fig5, fullfile(figDir, 'Figure5_EarlyAcrossSequence.pdf'), 'ContentType', 'vector');

%% Figure 6 - Early-window change relative to T1 (T1-T5)
% Same as Figure 5, but T1 of the same sequence is subtracted from every trial:
% value(Tn) = early(Tn) - early(T1), within each sequence (Hz). T1 is 0 by definition.
% This removes where each sequence started, so only the change since T1 is left.
% T3 and T4 equal the adaptive responses of Figure 3, in Hz instead of % of perturbation.
% Average within each participant (all sequences of that type, short and long pooled),
% then mean +/- SEM across participants (SEM = SD / sqrt(N)).

relT1 = {trialTable.F1ChangeEarly - t1EarlyF1, trialTable.F2ChangeEarly - t1EarlyF2};   % per trial, Hz

subjRel = nan(nSubjects, nTypes, nPosShow, 2);
for iSub = 1:nSubjects
    isSub = trialTable.SubjectID == subjectList(iSub);
    for iType = 1:nTypes
        isType = isSub & trialTable.SeqType == seqTypes{iType};
        for iPos = 1:nPosShow
            isCell = isType & trialTable.Position == posShow(iPos);
            for iFmt = 1:2
                subjRel(iSub, iType, iPos, iFmt) = mean(relT1{iFmt}(isCell), 'omitmissing');
            end
        end
    end
end

nRelSubj  = sum(~isnan(subjRel), 1);
relMean   = reshape(mean(subjRel, 1, 'omitmissing'), nTypes, nPosShow, 2);
relSEM    = reshape(std(subjRel, 0, 1, 'omitmissing') ./ sqrt(nRelSubj), nTypes, nPosShow, 2);

fmtLabels6 = {[char(916) 'F1 relative to T1 (Hz)'], [char(916) 'F2 relative to T1 (Hz)']};
relLim = nan(2, 2);
for iFmt = 1:2
    lowVal  = min(relMean(:,:,iFmt) - relSEM(:,:,iFmt), [], 'all');
    highVal = max(relMean(:,:,iFmt) + relSEM(:,:,iFmt), [], 'all');
    relLim(iFmt,:) = [2*floor(min(lowVal, 0)/2), 2*ceil(max(highVal, 0)/2)];
end

fig6 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 figWidth5 figHeight5]);
drawnow;  fig6.Position = [2 2 figWidth5 figHeight5];
set(fig6, 'DefaultAxesFontName','Arial', 'DefaultTextFontName','Arial');
annotation(fig6, 'textbox', [0 (figHeight5-1.1)/figHeight5 1 0.9/figHeight5], ...
    'String',['First 100 ms, change from T1 (T1' char(8211) 'T5)'], 'EdgeColor','none', ...
    'HorizontalAlignment','center', 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');

for iFmt = 1:2
    if iFmt == 1, yPos = yTop5; else, yPos = yBottom5; end
    yLim6 = relLim(iFmt,:);
    ax = axes(fig6, 'Units','centimeters', 'Position',[leftMargin5 yPos axWidth5 axHeight5]);
    hold(ax, 'on');
    patch(ax, [1.5 3.5 3.5 1.5], [yLim6(1) yLim6(1) yLim6(2) yLim6(2)], bandColor, 'EdgeColor','none');
    plot(ax, [0.5 nPosShow+0.5], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);

    for iType = 1:nTypes
        xVal = (1:nPosShow) + xJitter(iType);
        mVal = relMean(iType, :, iFmt);
        sVal = relSEM(iType, :, iFmt);
        plot(ax, xVal, mVal, '-', 'Color',lineColors(iType,:), 'LineWidth',1.8);
        errorbar(ax, xVal, mVal, sVal, 'LineStyle','none', 'Color',lineColors(iType,:), 'LineWidth',1.1, 'CapSize',0);
        plot(ax, xVal, mVal, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
            'MarkerEdgeColor','w', 'LineWidth',0.8);
    end

    set(ax, 'XLim',[0.5 nPosShow+0.5], 'XTick',1:nPosShow, 'YLim',yLim6, ...
        'FontSize',9, 'TickDir','out', 'TickLength',[0.02 0.02], 'LineWidth',0.8, 'Box','off', ...
        'XColor',[0.15 0.15 0.15], 'YColor',[0.15 0.15 0.15], 'Layer','top');
    ax.YGrid = 'on';  ax.GridColor = [0.88 0.88 0.88];  ax.GridAlpha = 1;
    if iFmt == 1
        ax.XTickLabel = {};
    else
        ax.XTickLabel = compose('T%d', 1:nPosShow);
        xlabel(ax, 'Trial position in sequence', 'FontSize',10, 'Interpreter','none');
    end
    ylabel(ax, fmtLabels6{iFmt}, 'FontSize',10);
    tagText = text(ax, 0, 0, char('A' + iFmt - 1), 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');
    tagText.Units = 'centimeters';  tagText.Position = [-1.6 axHeight5+0.35 0];
end

% feedback key (same as Figure 1)
axKey6 = axes(fig6, 'Units','centimeters', 'Position',[leftMargin5 keyY axWidth5 keyHeight]);
hold(axKey6, 'on');
set(axKey6, 'XLim',[0.5 nPosShow+0.5], 'YLim',[0.4 4.6], 'Visible','off');
patch(axKey6, [1.5 3.5 3.5 1.5], [0.4 0.4 4.6 4.6], bandColor, 'EdgeColor','none');
for iType = 1:nTypes
    yRow = 5 - iType;
    for iPos = 1:nPosShow
        switch fbPattern{iType}(iPos)
            case 'G'
                plot(axKey6, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbGreen, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
            case 'R'
                plot(axKey6, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbRed, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
            otherwise
                plot(axKey6, iPos, yRow, 'o', 'MarkerSize',6, 'MarkerFaceColor','w', 'MarkerEdgeColor',fbNone, 'LineWidth',0.8);
        end
    end
    plot(axKey6, [-0.45 0.05], [yRow yRow], '-', 'Color',lineColors(iType,:), 'LineWidth',1.8, 'Clipping','off');
    plot(axKey6, -0.20, yRow, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
        'MarkerEdgeColor','w', 'Clipping','off');
    text(axKey6, -0.60, yRow, typeLabels{iType}, 'HorizontalAlignment','right', 'FontSize',8.5, 'Interpreter','none');
end

fprintf('Figure 6: participants per point (min-max): %d-%d\n', min(nRelSubj(:)), max(nRelSubj(:)));

exportgraphics(fig6, fullfile(figDir, 'Figure6_EarlyRelativeToT1.png'), 'Resolution', 300);
exportgraphics(fig6, fullfile(figDir, 'Figure6_EarlyRelativeToT1.pdf'), 'ContentType', 'vector');

%% Figure 7 - Early-window change relative to T2 (T1-T5)
% Same as Figure 6, but T2 of the same sequence is subtracted from every trial:
% value(Tn) = early(Tn) - early(T2), within each sequence (Hz). T2 is 0 by definition.
% T2's first 100 ms come before any perturbation is heard and before any feedback in the
% sequence, so differences between conditions there can only be chance; this removes them.
% T3 - T2: change after the T2 perturbation and T2 feedback. T4 - T2: after both.
% Average within each participant (all sequences of that type, short and long pooled),
% then mean +/- SEM across participants (SEM = SD / sqrt(N)).

t2EarlyF1 = nan(nAll, 1);
t2EarlyF2 = nan(nAll, 1);
for iSeq = 1:max(seqID)
    inSeq = find(seqID == iSeq);
    rowT2 = inSeq(trialTable.Position(inSeq) == 2);
    if isempty(rowT2), continue; end
    t2EarlyF1(inSeq) = trialTable.F1ChangeEarly(rowT2(1));
    t2EarlyF2(inSeq) = trialTable.F2ChangeEarly(rowT2(1));
end
relT2 = {trialTable.F1ChangeEarly - t2EarlyF1, trialTable.F2ChangeEarly - t2EarlyF2};   % per trial, Hz

subjRel2 = nan(nSubjects, nTypes, nPosShow, 2);
for iSub = 1:nSubjects
    isSub = trialTable.SubjectID == subjectList(iSub);
    for iType = 1:nTypes
        isType = isSub & trialTable.SeqType == seqTypes{iType};
        for iPos = 1:nPosShow
            isCell = isType & trialTable.Position == posShow(iPos);
            for iFmt = 1:2
                subjRel2(iSub, iType, iPos, iFmt) = mean(relT2{iFmt}(isCell), 'omitmissing');
            end
        end
    end
end

nRelSubj2  = sum(~isnan(subjRel2), 1);
relMean2   = reshape(mean(subjRel2, 1, 'omitmissing'), nTypes, nPosShow, 2);
relSEM2    = reshape(std(subjRel2, 0, 1, 'omitmissing') ./ sqrt(nRelSubj2), nTypes, nPosShow, 2);

fmtLabels7 = {[char(916) 'F1 relative to T2 (Hz)'], [char(916) 'F2 relative to T2 (Hz)']};
relLim2 = nan(2, 2);
for iFmt = 1:2
    lowVal  = min(relMean2(:,:,iFmt) - relSEM2(:,:,iFmt), [], 'all');
    highVal = max(relMean2(:,:,iFmt) + relSEM2(:,:,iFmt), [], 'all');
    relLim2(iFmt,:) = [2*floor(min(lowVal, 0)/2), 2*ceil(max(highVal, 0)/2)];
end

fig7 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 figWidth5 figHeight5]);
drawnow;  fig7.Position = [2 2 figWidth5 figHeight5];
set(fig7, 'DefaultAxesFontName','Arial', 'DefaultTextFontName','Arial');
annotation(fig7, 'textbox', [0 (figHeight5-1.1)/figHeight5 1 0.9/figHeight5], ...
    'String',['First 100 ms, change from T2 (T1' char(8211) 'T5)'], 'EdgeColor','none', ...
    'HorizontalAlignment','center', 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');

for iFmt = 1:2
    if iFmt == 1, yPos = yTop5; else, yPos = yBottom5; end
    yLim7 = relLim2(iFmt,:);
    ax = axes(fig7, 'Units','centimeters', 'Position',[leftMargin5 yPos axWidth5 axHeight5]);
    hold(ax, 'on');
    patch(ax, [1.5 3.5 3.5 1.5], [yLim7(1) yLim7(1) yLim7(2) yLim7(2)], bandColor, 'EdgeColor','none');
    plot(ax, [0.5 nPosShow+0.5], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);

    for iType = 1:nTypes
        xVal = (1:nPosShow) + xJitter(iType);
        mVal = relMean2(iType, :, iFmt);
        sVal = relSEM2(iType, :, iFmt);
        plot(ax, xVal, mVal, '-', 'Color',lineColors(iType,:), 'LineWidth',1.8);
        errorbar(ax, xVal, mVal, sVal, 'LineStyle','none', 'Color',lineColors(iType,:), 'LineWidth',1.1, 'CapSize',0);
        plot(ax, xVal, mVal, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
            'MarkerEdgeColor','w', 'LineWidth',0.8);
    end

    set(ax, 'XLim',[0.5 nPosShow+0.5], 'XTick',1:nPosShow, 'YLim',yLim7, ...
        'FontSize',9, 'TickDir','out', 'TickLength',[0.02 0.02], 'LineWidth',0.8, 'Box','off', ...
        'XColor',[0.15 0.15 0.15], 'YColor',[0.15 0.15 0.15], 'Layer','top');
    ax.YGrid = 'on';  ax.GridColor = [0.88 0.88 0.88];  ax.GridAlpha = 1;
    if iFmt == 1
        ax.XTickLabel = {};
    else
        ax.XTickLabel = compose('T%d', 1:nPosShow);
        xlabel(ax, 'Trial position in sequence', 'FontSize',10, 'Interpreter','none');
    end
    ylabel(ax, fmtLabels7{iFmt}, 'FontSize',10);
    tagText = text(ax, 0, 0, char('A' + iFmt - 1), 'FontSize',14, 'FontWeight','bold', 'Interpreter','none');
    tagText.Units = 'centimeters';  tagText.Position = [-1.6 axHeight5+0.35 0];
end

% feedback key (same as Figure 1)
axKey7 = axes(fig7, 'Units','centimeters', 'Position',[leftMargin5 keyY axWidth5 keyHeight]);
hold(axKey7, 'on');
set(axKey7, 'XLim',[0.5 nPosShow+0.5], 'YLim',[0.4 4.6], 'Visible','off');
patch(axKey7, [1.5 3.5 3.5 1.5], [0.4 0.4 4.6 4.6], bandColor, 'EdgeColor','none');
for iType = 1:nTypes
    yRow = 5 - iType;
    for iPos = 1:nPosShow
        switch fbPattern{iType}(iPos)
            case 'G'
                plot(axKey7, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbGreen, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
            case 'R'
                plot(axKey7, iPos, yRow, 'o', 'MarkerSize',7, 'MarkerFaceColor',fbRed, 'MarkerEdgeColor',[0.1 0.1 0.1], 'LineWidth',0.6);
            otherwise
                plot(axKey7, iPos, yRow, 'o', 'MarkerSize',6, 'MarkerFaceColor','w', 'MarkerEdgeColor',fbNone, 'LineWidth',0.8);
        end
    end
    plot(axKey7, [-0.45 0.05], [yRow yRow], '-', 'Color',lineColors(iType,:), 'LineWidth',1.8, 'Clipping','off');
    plot(axKey7, -0.20, yRow, markerList{iType}, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), ...
        'MarkerEdgeColor','w', 'Clipping','off');
    text(axKey7, -0.60, yRow, typeLabels{iType}, 'HorizontalAlignment','right', 'FontSize',8.5, 'Interpreter','none');
end

fprintf('Figure 7: participants per point (min-max): %d-%d\n', min(nRelSubj2(:)), max(nRelSubj2(:)));

exportgraphics(fig7, fullfile(figDir, 'Figure7_EarlyRelativeToT2.png'), 'Resolution', 300);
exportgraphics(fig7, fullfile(figDir, 'Figure7_EarlyRelativeToT2.pdf'), 'ContentType', 'vector');

%% Figure 8 - Effect of feedback on adaptation (change from T2)
% Uses the T2-corrected early values of Figure 7 (Hz), one value per sequence:
%   T3 - T2 = early(T3) - early(T2): change after the T2 perturbation and T2 feedback.
%   T4 - T2 = early(T4) - early(T2): change after both perturbations and both feedbacks.
% Left column: T3 - T2 split by T2 feedback (green vs red); grey lines pair each participant.
% Right column: T4 - T2 for each sequence type.
% Dots = participants (mean over their sequences of that group); boxes beside the dots.
% Stats (single sequences, random intercept per participant):
%   T3 - T2 ~ FeedbackT2 + (1|Subject)       (T3 feedback is given after T3, so not included)
%   T4 - T2 ~ FeedbackT2 * FeedbackT3 + (1|Subject)
% Opposing the perturbation = F1 below 0, F2 above 0.

relPos8  = [3 4];
seqRelT2 = nan(nSeq, 2, 2);                 % sequence x [T3 T4] x formant
for iSeq = 1:nSeq
    inSeq = seqID == seqKey(iSeq);
    for iP = 1:2
        isRow = inSeq & trialTable.Position == relPos8(iP);
        for iFmt = 1:2
            seqRelT2(iSeq, iP, iFmt) = mean(relT2{iFmt}(isRow), 'omitmissing');
        end
    end
end

% ---- mixed models ----
modelForm8 = {'Response ~ FeedbackT2 + (1|Subject)', 'Response ~ FeedbackT2*FeedbackT3 + (1|Subject)'};
respNames8 = {'T3 - T2', 'T4 - T2'};
fbStats    = table;
fbP        = nan(2, 2, 3);                  % [T3 T4] x formant x [FbT2 FbT3 FbT2:FbT3]
termNames8 = {'FeedbackT2', 'FeedbackT3', 'FeedbackT2:FeedbackT3'};
for iFmt = 1:2
    for iP = 1:2
        modelData = table(seqRelT2(:, iP, iFmt), categorical(seqTable.SubjectID), ...
            categorical(seqTable.FeedbackT2), categorical(seqTable.FeedbackT3), ...
            'VariableNames', {'Response','Subject','FeedbackT2','FeedbackT3'});
        modelData  = modelData(~isnan(modelData.Response), :);
        mixedModel = fitlme(modelData, modelForm8{iP});
        anovaOut   = anova(mixedModel, 'DFMethod', 'satterthwaite');
        fprintf('\n%s, %s:  %s\n', formantNames{iFmt}, respNames8{iP}, modelForm8{iP});
        disp(mixedModel.Coefficients);
        nTerms  = numel(anovaOut.Term);
        fbStats = [fbStats; table(repmat(string(formantNames{iFmt}), nTerms, 1), ...
            repmat(string(respNames8{iP}), nTerms, 1), string(anovaOut.Term), ...
            anovaOut.FStat, anovaOut.DF1, anovaOut.DF2, anovaOut.pValue, ...
            'VariableNames', {'Formant','Response','Term','F','DF1','DF2','p'})];
        for iTerm = 1:3
            isTerm = strcmp(string(anovaOut.Term), termNames8{iTerm});
            if any(isTerm), fbP(iP, iFmt, iTerm) = anovaOut.pValue(isTerm); end
        end
    end
end
disp(fbStats);
writetable(fbStats, fullfile(figDir, 'Figure8_FeedbackModels.csv'));

% ---- participant values ----
fbLevels = {'+', '-'};
fbNames8 = {'Green on T2', 'Red on T2'};
fbCols8  = [fbGreen; fbRed];
subjT3   = nan(nSubjects, 2, 2);            % participant x [green red] x formant
subjT4   = nan(nSubjects, nTypes, 2);       % participant x sequence type x formant
for iSub = 1:nSubjects
    isSub = seqTable.SubjectID == subjectList(iSub);
    for iLev = 1:2
        isCell = isSub & seqTable.FeedbackT2 == fbLevels{iLev};
        subjT3(iSub, iLev, :) = mean(seqRelT2(isCell, 1, :), 1, 'omitmissing');
    end
    for iType = 1:nTypes
        isCell = isSub & seqTable.SeqType == seqTypes{iType};
        subjT4(iSub, iType, :) = mean(seqRelT2(isCell, 2, :), 1, 'omitmissing');
    end
end

pText = @(p) sprintf('p = %.3f', p);
fmtLabels8 = {[char(916) 'F1 relative to T2 (Hz)'], [char(916) 'F2 relative to T2 (Hz)']};

fig8 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 26 17]);
drawnow;  fig8.Position = [2 2 26 17];
layout8 = tiledlayout(fig8, 2, 3, 'TileSpacing','compact', 'Padding','compact');
title(layout8, 'Effect of feedback on adaptation (change from T2, first 100 ms)', ...
    'FontName','Arial', 'FontSize',14, 'FontWeight','bold');

for iFmt = 1:2
    allVals = [reshape(subjT3(:,:,iFmt), [], 1); reshape(subjT4(:,:,iFmt), [], 1)];
    lim8    = 1.25 * max(abs(allVals), [], 'omitmissing');

    % left: T3 - T2 by T2 feedback
    ax = nexttile(layout8);
    hold(ax, 'on');
    plot(ax, [0.3 2.7], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
    plot(ax, [1 2], subjT3(:, :, iFmt)', '-', 'Color',[0.6 0.6 0.6 0.5], 'LineWidth',0.7);
    for iLev = 1:2
        vals = subjT3(:, iLev, iFmt);
        boxchart(ax, (iLev + 0.32*(2*iLev-3)) * ones(size(vals)), vals, 'BoxFaceColor',fbCols8(iLev,:), ...
            'BoxFaceAlpha',0.25, 'WhiskerLineColor',fbCols8(iLev,:), 'MarkerStyle','none', 'BoxWidth',0.3, 'LineWidth',1.2);
        scatter(ax, iLev * ones(size(vals)), vals, 26, fbCols8(iLev,:), 'filled', 'MarkerEdgeColor','w', 'LineWidth',0.5);
    end
    text(ax, 1.5, 0.92*lim8, ['T2 feedback: ' pText(fbP(1, iFmt, 1))], 'HorizontalAlignment','center', 'FontSize',9);
    set(ax, 'XLim',[0.3 2.7], 'XTick',[1 2], 'XTickLabel',fbNames8, 'YLim',[-lim8 lim8], ...
        'FontName','Arial', 'FontSize',10, 'TickDir','out', 'LineWidth',0.8, 'Box','off');
    ylabel(ax, fmtLabels8{iFmt}, 'FontSize',11);
    if iFmt == 1, title(ax, 'T3 - T2', 'FontSize',12, 'FontWeight','bold'); end
    text(ax, -0.18, 1.06, char('A' + 2*(iFmt-1)), 'Units','normalized', 'FontSize',14, 'FontWeight','bold');

    % right: T4 - T2 by sequence type (spans two tiles)
    ax = nexttile(layout8, [1 2]);
    hold(ax, 'on');
    plot(ax, [0.3 nTypes+0.7], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
    for iType = 1:nTypes
        vals = subjT4(:, iType, iFmt);
        boxchart(ax, (iType + 0.3) * ones(size(vals)), vals, 'BoxFaceColor',lineColors(iType,:), ...
            'BoxFaceAlpha',0.25, 'WhiskerLineColor',lineColors(iType,:), 'MarkerStyle','none', 'BoxWidth',0.3, 'LineWidth',1.2);
        scatter(ax, (iType - 0.1) * ones(size(vals)), vals, 26, lineColors(iType,:), 'filled', ...
            'MarkerEdgeColor','w', 'LineWidth',0.5);
    end
    text(ax, (nTypes+1)/2, 0.92*lim8, sprintf('T2 fb: %s    T3 fb: %s    T2 fb x T3 fb: %s', ...
        pText(fbP(2,iFmt,1)), pText(fbP(2,iFmt,2)), pText(fbP(2,iFmt,3))), 'HorizontalAlignment','center', 'FontSize',9);
    set(ax, 'XLim',[0.3 nTypes+0.7], 'XTick',1:nTypes, 'XTickLabel',typeTitles, 'YLim',[-lim8 lim8], ...
        'FontName','Arial', 'FontSize',10, 'TickDir','out', 'LineWidth',0.8, 'Box','off');
    if iFmt == 1, title(ax, 'T4 - T2', 'FontSize',12, 'FontWeight','bold'); end
    text(ax, -0.08, 1.06, char('B' + 2*(iFmt-1)), 'Units','normalized', 'FontSize',14, 'FontWeight','bold');
end

exportgraphics(fig8, fullfile(figDir, 'Figure8_FeedbackEffect.png'), 'Resolution', 300);
exportgraphics(fig8, fullfile(figDir, 'Figure8_FeedbackEffect.pdf'), 'ContentType', 'vector');

%% Figure 9 - Trial-to-trial change after green vs red feedback
% One value per sequence, from the early window (0-100 ms, Hz):
%   T3 - T2 = early(T3) - early(T2): change after T2 (perturbation + T2 feedback)
%   T4 - T3 = early(T4) - early(T3): change after T3 (perturbation + T3 feedback)
% Left: T3 - T2 split by T2 feedback. Right: T4 - T3 split by T3 feedback.
% Dots = participants (mean over their sequences with that feedback); grey lines pair each
% participant's green and red values; boxes beside the dots.
% Mixed models on single sequences (random intercept per participant):
%   T3 - T2 ~ FeedbackT2 + (1|Subject)
%   T4 - T3 ~ FeedbackT3 + (1|Subject)
% Estimate shown = red minus green (Hz). Opposing the perturbation = F1 below 0, F2 above 0.

earlyCols = {trialTable.F1ChangeEarly, trialTable.F2ChangeEarly};
seqStep   = nan(nSeq, 2, 2);                % sequence x [T3-T2, T4-T3] x formant
for iSeq = 1:nSeq
    inSeq = seqID == seqKey(iSeq);
    for iFmt = 1:2
        earlyVal = nan(1, 4);
        for iPos = 2:4
            v = earlyCols{iFmt}(inSeq & trialTable.Position == iPos);
            if ~isempty(v), earlyVal(iPos) = v(1); end
        end
        seqStep(iSeq, 1, iFmt) = earlyVal(3) - earlyVal(2);
        seqStep(iSeq, 2, iFmt) = earlyVal(4) - earlyVal(3);
    end
end

stepNames  = {'T3 - T2', 'T4 - T3'};
stepFbCol  = {'FeedbackT2', 'FeedbackT3'};
stepFbName = {'T2 feedback', 'T3 feedback'};

% ---- mixed models ----
stepStats = table;
stepP     = nan(2, 2);                      % step x formant
stepEst   = nan(2, 2);                      % red - green (Hz)
for iFmt = 1:2
    for iStep = 1:2
        modelData = table(seqStep(:, iStep, iFmt), categorical(seqTable.SubjectID), ...
            categorical(seqTable.(stepFbCol{iStep}), {'+','-'}), ...
            'VariableNames', {'Response','Subject','Feedback'});
        modelData  = modelData(~isnan(modelData.Response), :);
        mixedModel = fitlme(modelData, 'Response ~ Feedback + (1|Subject)');
        coefTable  = mixedModel.Coefficients;
        isRed      = strcmp(coefTable.Name, 'Feedback_-');
        stepEst(iStep, iFmt) = coefTable.Estimate(isRed);
        stepP(iStep, iFmt)   = coefTable.pValue(isRed);
        stepStats = [stepStats; table(string(formantNames{iFmt}), string(stepNames{iStep}), ...
            string(stepFbName{iStep}), coefTable.Estimate(isRed), coefTable.SE(isRed), ...
            coefTable.tStat(isRed), coefTable.DF(isRed), coefTable.pValue(isRed), ...
            'VariableNames', {'Formant','Step','Factor','RedMinusGreen','SE','t','DF','p'})];
    end
end
disp(stepStats);
writetable(stepStats, fullfile(figDir, 'Figure9_StepFeedbackModels.csv'));

% ---- participant values ----
subjStep = nan(nSubjects, 2, 2, 2);         % participant x [green red] x step x formant
for iSub = 1:nSubjects
    isSub = seqTable.SubjectID == subjectList(iSub);
    for iStep = 1:2
        for iLev = 1:2
            isCell = isSub & seqTable.(stepFbCol{iStep}) == fbLevels{iLev};
            subjStep(iSub, iLev, iStep, :) = mean(seqStep(isCell, iStep, :), 1, 'omitmissing');
        end
    end
end

fbNames9   = {'Green', 'Red'};
fmtLabels9 = {[char(916) 'F1 change (Hz)'], [char(916) 'F2 change (Hz)']};

fig9 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 20 17]);
drawnow;  fig9.Position = [2 2 20 17];
layout9 = tiledlayout(fig9, 2, 2, 'TileSpacing','compact', 'Padding','compact');
title(layout9, 'Trial-to-trial change after green vs red feedback (first 100 ms)', ...
    'FontName','Arial', 'FontSize',13, 'FontWeight','bold');

for iFmt = 1:2
    lim9 = 1.25 * max(abs(reshape(subjStep(:,:,:,iFmt), [], 1)), [], 'omitmissing');
    for iStep = 1:2
        ax = nexttile(layout9);
        hold(ax, 'on');
        plot(ax, [0.3 2.7], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
        plot(ax, [1 2], subjStep(:, :, iStep, iFmt)', '-', 'Color',[0.6 0.6 0.6 0.5], 'LineWidth',0.7);
        for iLev = 1:2
            vals = subjStep(:, iLev, iStep, iFmt);
            boxchart(ax, (iLev + 0.32*(2*iLev-3)) * ones(size(vals)), vals, 'BoxFaceColor',fbCols8(iLev,:), ...
                'BoxFaceAlpha',0.25, 'WhiskerLineColor',fbCols8(iLev,:), 'MarkerStyle','none', ...
                'BoxWidth',0.3, 'LineWidth',1.2);
            scatter(ax, iLev * ones(size(vals)), vals, 26, fbCols8(iLev,:), 'filled', ...
                'MarkerEdgeColor','w', 'LineWidth',0.5);
        end
        text(ax, 1.5, 0.92*lim9, sprintf('red - green = %.1f Hz, p = %.3f', stepEst(iStep,iFmt), stepP(iStep,iFmt)), ...
            'HorizontalAlignment','center', 'FontSize',9);
        set(ax, 'XLim',[0.3 2.7], 'XTick',[1 2], 'XTickLabel',fbNames9, 'YLim',[-lim9 lim9], ...
            'FontName','Arial', 'FontSize',10, 'TickDir','out', 'LineWidth',0.8, 'Box','off');
        xlabel(ax, stepFbName{iStep}, 'FontSize',10);
        if iStep == 1, ylabel(ax, fmtLabels9{iFmt}, 'FontSize',11); end
        if iFmt == 1, title(ax, stepNames{iStep}, 'FontSize',12, 'FontWeight','bold'); end
        text(ax, -0.14, 1.06, char('A' + 2*(iFmt-1) + iStep - 1), 'Units','normalized', ...
            'FontSize',14, 'FontWeight','bold');
    end
end

exportgraphics(fig9, fullfile(figDir, 'Figure9_StepAfterFeedback.png'), 'Resolution', 300);
exportgraphics(fig9, fullfile(figDir, 'Figure9_StepAfterFeedback.pdf'), 'ContentType', 'vector');

%% Figure 10 - Change after green vs red feedback, both feedback events pooled
% Every sequence has two feedback events. Each event is paired with the change it can affect:
%   T2 feedback -> T3 - T2 = early(T3) - early(T2)
%   T3 feedback -> T4 - T3 = early(T4) - early(T3)
% Pooling both gives ~144 green and ~144 red events per participant (before exclusions),
% four times the 36 sequences of one sequence type.
% Dots = participants (mean over all their green or red events); grey lines pair each
% participant's green and red values; boxes beside the dots.
% Mixed models on single events (random intercept per participant):
%   Response ~ Feedback + (1|Subject)          red - green estimate (Hz)
%   Response ~ Feedback * Step + (1|Subject)   Feedback x Step tests whether the feedback
%                                              effect differs after T2 and after T3
%                                              (pooling is justified if it does not).
% Opposing the perturbation = F1 below 0, F2 above 0.

% ---- long table: one row per feedback event ----
eventSubj = [seqTable.SubjectID; seqTable.SubjectID];
eventFb   = [seqTable.FeedbackT2; seqTable.FeedbackT3];
eventStep = [repmat("T3-T2", nSeq, 1); repmat("T4-T3", nSeq, 1)];

pooledStats = table;
pooledEst   = nan(1, 2);
pooledP     = nan(1, 2);
interactP   = nan(1, 2);
subjPooled  = nan(nSubjects, 2, 2);         % participant x [green red] x formant
nEvents     = nan(nSubjects, 2, 2);

for iFmt = 1:2
    eventResp = [seqStep(:, 1, iFmt); seqStep(:, 2, iFmt)];
    modelData = table(eventResp, categorical(eventSubj), categorical(eventFb, {'+','-'}), ...
        categorical(eventStep), 'VariableNames', {'Response','Subject','Feedback','Step'});
    modelData = modelData(~isnan(modelData.Response), :);

    % red - green, pooled over both events
    modelMain = fitlme(modelData, 'Response ~ Feedback + (1|Subject)');
    coefTable = modelMain.Coefficients;
    isRed     = strcmp(coefTable.Name, 'Feedback_-');
    pooledEst(iFmt) = coefTable.Estimate(isRed);
    pooledP(iFmt)   = coefTable.pValue(isRed);

    % Feedback x Step: difference of the feedback effect between the two events
    modelStep = fitlme(modelData, 'Response ~ Feedback*Step + (1|Subject)', 'DummyVarCoding','effects');
    anovaOut  = anova(modelStep, 'DFMethod', 'satterthwaite');
    isInter   = strcmp(string(anovaOut.Term), 'Feedback:Step');
    interactP(iFmt) = anovaOut.pValue(isInter);

    fprintf('\n%s pooled: red - green = %.2f Hz (SE %.2f), t(%.0f) = %.2f, p = %.4f\n', ...
        formantNames{iFmt}, coefTable.Estimate(isRed), coefTable.SE(isRed), coefTable.DF(isRed), ...
        coefTable.tStat(isRed), coefTable.pValue(isRed));
    disp(anovaOut);

    nTerms = numel(anovaOut.Term);
    pooledStats = [pooledStats; ...
        table(string(formantNames{iFmt}), "Feedback + (1|Subject)", "Feedback (red - green)", ...
              coefTable.Estimate(isRed), coefTable.SE(isRed), coefTable.tStat(isRed), NaN, ...
              coefTable.DF(isRed), coefTable.pValue(isRed), ...
              'VariableNames', {'Formant','Model','Term','Estimate','SE','t','F','DF','p'}); ...
        table(repmat(string(formantNames{iFmt}), nTerms, 1), repmat("Feedback*Step + (1|Subject)", nTerms, 1), ...
              string(anovaOut.Term), nan(nTerms,1), nan(nTerms,1), nan(nTerms,1), anovaOut.FStat, ...
              anovaOut.DF2, anovaOut.pValue, ...
              'VariableNames', {'Formant','Model','Term','Estimate','SE','t','F','DF','p'})];

    % participant means over all green or red events
    for iSub = 1:nSubjects
        isSub = eventSubj == subjectList(iSub);
        for iLev = 1:2
            isCell = isSub & eventFb == fbLevels{iLev} & ~isnan(eventResp);
            subjPooled(iSub, iLev, iFmt) = mean(eventResp(isCell));
            nEvents(iSub, iLev, iFmt)    = sum(isCell);
        end
    end
end
disp(pooledStats);
writetable(pooledStats, fullfile(figDir, 'Figure10_PooledFeedbackModels.csv'));
fprintf('Events per participant (usable): green %d-%d, red %d-%d\n', ...
    min(nEvents(:,1,1)), max(nEvents(:,1,1)), min(nEvents(:,2,1)), max(nEvents(:,2,1)));

% ---- plot ----
fmtLabels10 = {[char(916) 'F1 change after feedback (Hz)'], [char(916) 'F2 change after feedback (Hz)']};

fig10 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 18 10]);
drawnow;  fig10.Position = [2 2 18 10];
layout10 = tiledlayout(fig10, 1, 2, 'TileSpacing','compact', 'Padding','compact');
title(layout10, 'Change after green vs red feedback (T2 and T3 events pooled)', ...
    'FontName','Arial', 'FontSize',13, 'FontWeight','bold');

for iFmt = 1:2
    lim10 = 1.35 * max(abs(reshape(subjPooled(:,:,iFmt), [], 1)), [], 'omitmissing');
    ax = nexttile(layout10);
    hold(ax, 'on');
    plot(ax, [0.3 2.7], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
    plot(ax, [1 2], subjPooled(:, :, iFmt)', '-', 'Color',[0.6 0.6 0.6 0.5], 'LineWidth',0.7);
    for iLev = 1:2
        vals = subjPooled(:, iLev, iFmt);
        boxchart(ax, (iLev + 0.32*(2*iLev-3)) * ones(size(vals)), vals, 'BoxFaceColor',fbCols8(iLev,:), ...
            'BoxFaceAlpha',0.25, 'WhiskerLineColor',fbCols8(iLev,:), 'MarkerStyle','none', ...
            'BoxWidth',0.3, 'LineWidth',1.2);
        scatter(ax, iLev * ones(size(vals)), vals, 26, fbCols8(iLev,:), 'filled', ...
            'MarkerEdgeColor','w', 'LineWidth',0.5);
    end
    text(ax, 1.5, 0.93*lim10, sprintf('red - green = %.1f Hz, p = %.3f', pooledEst(iFmt), pooledP(iFmt)), ...
        'HorizontalAlignment','center', 'FontSize',9);
    text(ax, 1.5, 0.80*lim10, sprintf('feedback x step: p = %.3f', interactP(iFmt)), ...
        'HorizontalAlignment','center', 'FontSize',9, 'Color',[0.35 0.35 0.35]);
    set(ax, 'XLim',[0.3 2.7], 'XTick',[1 2], 'XTickLabel',{'Green','Red'}, 'YLim',[-lim10 lim10], ...
        'FontName','Arial', 'FontSize',10, 'TickDir','out', 'LineWidth',0.8, 'Box','off');
    xlabel(ax, 'Feedback on the trial', 'FontSize',10);
    ylabel(ax, fmtLabels10{iFmt}, 'FontSize',11);
    text(ax, -0.16, 1.05, char('A' + iFmt - 1), 'Units','normalized', 'FontSize',14, 'FontWeight','bold');
end

exportgraphics(fig10, fullfile(figDir, 'Figure10_PooledFeedback.png'), 'Resolution', 300);
exportgraphics(fig10, fullfile(figDir, 'Figure10_PooledFeedback.pdf'), 'ContentType', 'vector');

%% Figure 11 - One measure on the e-a line: compensation after green vs red feedback
% F1 and F2 change (first 100 ms) projected onto each participant's e->a line and divided
% by the e-a distance:  Comp = -(dF1*cos(theta) + dF2*sin(theta)) / eaDist x 100.
% theta = pertAng and eaDist = pertAmp from expDesign. Positive = away from a (opposing).
% A: Comp(Tn) - Comp(T2) for each sequence type, mean +/- SEM across participants.
% B: T3 - T2 by T2 feedback. C: T4 - T3 by T3 feedback. D: both events pooled.

pertAngle11 = nan(nAll, 1);
for iSub = 1:nSubjects
    for iBlk = blockList
        isBlock = trialTable.SubjectID == subjectList(iSub) & trialTable.Block == iBlk;
        if ~any(isBlock), continue; end
        blockDir   = fullfile(dataDir, char(subjectList(iSub)), taskName, sprintf('Block%d', iBlk));
        designFile = dir(fullfile(blockDir, '*_expDesign.mat'));
        if isempty(designFile), continue; end
        designData = load(fullfile(blockDir, designFile(1).name));
        designData = designData.expDesign;
        pertAngle11(isBlock) = designData.pertAng(find(designData.pertStatus == 1, 1));
    end
end

compEarly11 = -(trialTable.F1ChangeEarly .* cos(pertAngle11) + ...
                trialTable.F2ChangeEarly .* sin(pertAngle11)) ./ trialTable.PertAmp * 100;

seqComp11 = nan(nSeq, nPosShow);
for iSeq = 1:nSeq
    inSeq = seqID == seqKey(iSeq);
    for iPos = 1:nPosShow
        compVal = compEarly11(inSeq & trialTable.Position == posShow(iPos));
        if ~isempty(compVal), seqComp11(iSeq, iPos) = compVal(1); end
    end
end
seqRelT2_11 = seqComp11 - seqComp11(:, 2);
seqStep11   = [seqComp11(:, 3) - seqComp11(:, 2), seqComp11(:, 4) - seqComp11(:, 3)];

subjRel11 = nan(nSubjects, nTypes, nPosShow);
for iSub = 1:nSubjects
    for iType = 1:nTypes
        isCell = seqTable.SubjectID == subjectList(iSub) & seqTable.SeqType == seqTypes{iType};
        subjRel11(iSub, iType, :) = mean(seqRelT2_11(isCell, :), 1, 'omitmissing');
    end
end
relMean11 = reshape(mean(subjRel11, 1, 'omitmissing'), nTypes, nPosShow);
relSEM11  = reshape(std(subjRel11, 0, 1, 'omitmissing') ./ sqrt(sum(~isnan(subjRel11), 1)), nTypes, nPosShow);

subjStep11   = nan(nSubjects, 2, 2);
subjPooled11 = nan(nSubjects, 2);
eventResp11  = [seqStep11(:, 1); seqStep11(:, 2)];
for iSub = 1:nSubjects
    isSubSeq   = seqTable.SubjectID == subjectList(iSub);
    isSubEvent = eventSubj == subjectList(iSub);
    for iLev = 1:2
        for iStep = 1:2
            isCell = isSubSeq & seqTable.(stepFbCol{iStep}) == fbLevels{iLev};
            subjStep11(iSub, iLev, iStep) = mean(seqStep11(isCell, iStep), 'omitmissing');
        end
        subjPooled11(iSub, iLev) = mean(eventResp11(isSubEvent & eventFb == fbLevels{iLev}), 'omitmissing');
    end
end

stats11 = table;
est11   = nan(1, 3);
p11     = nan(1, 3);
for iStep = 1:2
    modelData = table(seqStep11(:, iStep), categorical(seqTable.SubjectID), ...
        categorical(seqTable.(stepFbCol{iStep}), {'+','-'}), ...
        'VariableNames', {'Response','Subject','Feedback'});
    modelData  = modelData(~isnan(modelData.Response), :);
    mixedModel = fitlme(modelData, 'Response ~ Feedback + (1|Subject)');
    coefTable  = mixedModel.Coefficients;
    isRed      = strcmp(coefTable.Name, 'Feedback_-');
    est11(iStep) = coefTable.Estimate(isRed);
    p11(iStep)   = coefTable.pValue(isRed);
    stats11 = [stats11; table(string(stepNames{iStep}), "Response ~ Feedback + (1|Subject)", ...
        "Feedback (red - green)", coefTable.Estimate(isRed), coefTable.SE(isRed), coefTable.tStat(isRed), ...
        NaN, coefTable.DF(isRed), coefTable.pValue(isRed), ...
        'VariableNames', {'Step','Model','Term','Estimate','SE','t','F','DF','p'})];
end

modelData = table(eventResp11, categorical(eventSubj), categorical(eventFb, {'+','-'}), categorical(eventStep), ...
    'VariableNames', {'Response','Subject','Feedback','Step'});
modelData = modelData(~isnan(modelData.Response), :);
modelMain = fitlme(modelData, 'Response ~ Feedback + (1|Subject)');
coefTable = modelMain.Coefficients;
isRed     = strcmp(coefTable.Name, 'Feedback_-');
est11(3)  = coefTable.Estimate(isRed);
p11(3)    = coefTable.pValue(isRed);
modelStep  = fitlme(modelData, 'Response ~ Feedback*Step + (1|Subject)', 'DummyVarCoding','effects');
anovaStep  = anova(modelStep, 'DFMethod', 'satterthwaite');
interP11   = anovaStep.pValue(strcmp(string(anovaStep.Term), 'Feedback:Step'));
nTerms     = numel(anovaStep.Term);
stats11 = [stats11; ...
    table("Pooled", "Response ~ Feedback + (1|Subject)", "Feedback (red - green)", ...
          coefTable.Estimate(isRed), coefTable.SE(isRed), coefTable.tStat(isRed), NaN, ...
          coefTable.DF(isRed), coefTable.pValue(isRed), ...
          'VariableNames', {'Step','Model','Term','Estimate','SE','t','F','DF','p'}); ...
    table(repmat("Pooled", nTerms, 1), repmat("Response ~ Feedback*Step + (1|Subject)", nTerms, 1), ...
          string(anovaStep.Term), nan(nTerms,1), nan(nTerms,1), nan(nTerms,1), anovaStep.FStat, ...
          anovaStep.DF2, anovaStep.pValue, ...
          'VariableNames', {'Step','Model','Term','Estimate','SE','t','F','DF','p'})];
disp(stats11);
writetable(stats11, fullfile(figDir, 'Figure11_EaProjection.csv'));
fprintf('Figure 11: participants per point (min-max): %d-%d\n', ...
    min(sum(~isnan(subjRel11), 1), [], 'all'), max(sum(~isnan(subjRel11), 1), [], 'all'));

eaLabel     = [char(603) char(8211) char(230)];
compLabel11 = ['Compensation re: T2 (% of ' eaLabel ' distance)'];
stepLabel11 = ['Change in compensation (% of ' eaLabel ' distance)'];
panelData11 = {subjStep11(:, :, 1), subjStep11(:, :, 2), subjPooled11};
panelName11 = {['T3 ' char(8722) ' T2'], ['T4 ' char(8722) ' T3'], 'T2 and T3 events pooled'};
panelFb11   = {'Feedback on T2', 'Feedback on T3', 'Feedback on the trial'};

relLim11 = [2*floor(min([relMean11(:) - relSEM11(:); 0])/2), 2*ceil(max([relMean11(:) + relSEM11(:); 0])/2)];
stepLim11 = 1.30 * max(abs([subjStep11(:); subjPooled11(:)]), [], 'omitmissing');

fig11 = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 24 19]);
drawnow;  fig11.Position = [2 2 24 19];
layout11 = tiledlayout(fig11, 2, 3, 'TileSpacing','compact', 'Padding','compact');
title(layout11, ['Compensation along the ' eaLabel ' line (first 100 ms)'], ...
    'FontName','Arial', 'FontSize',14, 'FontWeight','bold');

ax = nexttile(layout11, [1 3]);
hold(ax, 'on');
patch(ax, [1.5 3.5 3.5 1.5], [relLim11(1) relLim11(1) relLim11(2) relLim11(2)], bandColor, 'EdgeColor','none');
plot(ax, [0.5 nPosShow+0.5], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
typeHandles11 = gobjects(1, nTypes);
for iType = 1:nTypes
    xVal = (1:nPosShow) + xJitter(iType);
    errorbar(ax, xVal, relMean11(iType, :), relSEM11(iType, :), 'LineStyle','none', ...
        'Color',lineColors(iType,:), 'LineWidth',1.1, 'CapSize',0);
    typeHandles11(iType) = plot(ax, xVal, relMean11(iType, :), '-o', 'Color',lineColors(iType,:), ...
        'LineWidth',1.8, 'MarkerSize',6.5, 'MarkerFaceColor',lineColors(iType,:), 'MarkerEdgeColor','w');
end
set(ax, 'XLim',[0.5 nPosShow+0.5], 'XTick',1:nPosShow, 'XTickLabel',compose('T%d', 1:nPosShow), ...
    'YLim',relLim11, 'FontName','Arial', 'FontSize',10, 'TickDir','out', 'LineWidth',0.8, 'Box','off', 'Layer','top');
ax.YGrid = 'on';  ax.GridColor = [0.88 0.88 0.88];  ax.GridAlpha = 1;
xlabel(ax, 'Trial position in sequence', 'FontSize',10);
ylabel(ax, compLabel11, 'FontSize',10);
legend(ax, typeHandles11, typeLabels, 'Location','eastoutside', 'Box','off', 'FontSize',9);
text(ax, -0.06, 1.06, 'A', 'Units','normalized', 'FontSize',14, 'FontWeight','bold');

for iPanel = 1:3
    ax = nexttile(layout11);
    hold(ax, 'on');
    panelVals = panelData11{iPanel};
    plot(ax, [0.3 2.7], [0 0], '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.8);
    plot(ax, [1 2], panelVals', '-', 'Color',[0.6 0.6 0.6 0.5], 'LineWidth',0.7);
    for iLev = 1:2
        vals = panelVals(:, iLev);
        boxchart(ax, (iLev + 0.32*(2*iLev-3)) * ones(size(vals)), vals, 'BoxFaceColor',fbCols8(iLev,:), ...
            'BoxFaceAlpha',0.25, 'WhiskerLineColor',fbCols8(iLev,:), 'MarkerStyle','none', ...
            'BoxWidth',0.3, 'LineWidth',1.2);
        scatter(ax, iLev * ones(size(vals)), vals, 26, fbCols8(iLev,:), 'filled', ...
            'MarkerEdgeColor','w', 'LineWidth',0.5);
    end
    text(ax, 1.5, 0.93*stepLim11, sprintf('red - green = %.2f%%, p = %.3f', est11(iPanel), p11(iPanel)), ...
        'HorizontalAlignment','center', 'FontSize',9);
    if iPanel == 3
        text(ax, 1.5, 0.81*stepLim11, sprintf('feedback x step: p = %.3f', interP11), ...
            'HorizontalAlignment','center', 'FontSize',9, 'Color',[0.35 0.35 0.35]);
    end
    set(ax, 'XLim',[0.3 2.7], 'XTick',[1 2], 'XTickLabel',{'Green','Red'}, 'YLim',[-stepLim11 stepLim11], ...
        'FontName','Arial', 'FontSize',10, 'TickDir','out', 'LineWidth',0.8, 'Box','off');
    title(ax, panelName11{iPanel}, 'FontSize',11, 'FontWeight','bold');
    xlabel(ax, panelFb11{iPanel}, 'FontSize',10);
    if iPanel == 1
        ylabel(ax, stepLabel11, 'FontSize',10);
    else
        ax.YTickLabel = {};
    end
    text(ax, -0.14, 1.06, char('A' + iPanel), 'Units','normalized', 'FontSize',14, 'FontWeight','bold');
end

exportgraphics(fig11, fullfile(figDir, 'Figure11_EaProjection.png'), 'Resolution', 300);
exportgraphics(fig11, fullfile(figDir, 'Figure11_EaProjection.pdf'), 'ContentType', 'vector');
