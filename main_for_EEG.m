% Code used for parameter values extraction from EEG recordings.
% Author: Lena Bogdanowicz
% Paper : Bogdanowicz et al., Morphological parameterisation of the auditory 
%         P50 in paired-click sensory gating: an exploratory study in 
%         anorexia nervosa

set(groot, 'defaultTextInterpreter'         , 'latex');
set(groot, 'defaultLegendInterpreter'       , 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'DefaultFigureColor'             , 'w'    );

close all;
clear all;

patient_index = X; 

    [EEG, command] = pop_loadeep_v4(file_path); % file_path
    
    fs = 625;  % Sampling frequency [Hz].
    
    gating = [];  % Indices of gating stimuli [samples].
    gated  = [];  % Indices of gated  stimuli [samples].
    
    for ii = 1:length(EEG.event)
        if str2double(EEG.event(ii).type) == 1 
            gating = [gating, EEG.event(ii).latency];
        elseif str2double(EEG.event(ii).type) == 2
            gated  = [gated , EEG.event(ii).latency];
        end
    end
    
    gating(find(gating == 0)) = [];
    gated (find(gated  == 0)) = [];
    
    if (length(gating) > length(gated))
        gating = gating(2:100);
    end
    
    ii = 1;
    while ii <= length(EEG.chanlocs)
        if string(EEG.chanlocs(ii).labels) == "Cz"
            channel = ii;
        end
        ii = ii + 1;
    end
    
    raw_signal = squeeze(EEG.data(channel, :));
    
    interp_factor = 8;
    raw_signal = interp(raw_signal, interp_factor, 100, 0.95);  % interpolation to fs=5000 Hz
  
    fs = fs * interp_factor; 
    
    if mod(length(raw_signal), 2) % If the number of samples is odd, remove the last sample.
        raw_signal(end) = [];
    end
    
    raw_signal = detrend(raw_signal, 5);
   
    % filtering
    load FIRforGating10to48Hz
    filtered_signal_uncut_Cz = filtfilt(numeratorCoefficients, 1, raw_signal); clear numeratorCoefficients;
 
    number_of_trials = length(gating);
    gated  = gated  * interp_factor;
    gating = gating * interp_factor;
    s2_s1_diff_vector = [gated - gating];
    min_diff_in_signal = min(s2_s1_diff_vector);
    
    EEG2D = zeros(fs + 1 + min_diff_in_signal -1 + 1 + min_diff_in_signal - 1, number_of_trials);  % times Time samples \times Trials.
    filtered_signal_cut_Cz = zeros(fs + 1 + min_diff_in_signal -1 + 1 + min_diff_in_signal - 1, number_of_trials);
    
    for tr = 1 : number_of_trials
        data_to_concatenate_gating = raw_signal(gating(tr) - fs : gating(tr) + min_diff_in_signal-1);
        data_to_concatenate_gated  = raw_signal(gated(tr)       : gated(tr)  + min_diff_in_signal-1);
        EEG2D(:, tr) = [data_to_concatenate_gating, data_to_concatenate_gated]; % \pm 1 second wrt gating stimulus onset.
    end
    
    for tr = 1 : number_of_trials
        data_to_concatenate_gating    = filtered_signal_uncut_Cz(gating(tr) - fs : gating(tr) + min_diff_in_signal-1);
        data_to_concatenate_gated     = filtered_signal_uncut_Cz(gated(tr)       : gated(tr)  + min_diff_in_signal-1);
        filtered_signal_cut_Cz(:, tr) = [data_to_concatenate_gating, data_to_concatenate_gated]; % \pm 1 second wrt gating stimulus onset.
    end
    
    % EEG.data contains channels x signal, gating contains indices of gating-
    % stimuli in signal, so we're taking signal corresponding to
    % time indices of -1s from stimuli stimuli +1 s after 1st stimuli
     
    EEG_mean_trials = mean(EEG2D, 2); % mean unfiltered signal
    
    filtered_signal_Cz_mean = mean(filtered_signal_cut_Cz,2); % mean filtered signal
    
    t1 = -1 : 1/fs : (min_diff_in_signal - 1) / fs;  % Discrete time domain [s].
    t2 = (min_diff_in_signal)/fs : 1/fs : (min_diff_in_signal + min_diff_in_signal - 1) / fs;
    t = [t1, t2];
    signal = EEG_mean_trials; 
    
    filtered = filtered_signal_Cz_mean;
   
    checked_and_filtered_indices = find(filtered ~= 0);  % Ignore zeroes at the beginning and at the end.
    checked_indices = find(signal ~= 0);  % Ignore zeroes at the beginning and at the end.
    
    checked_and_filtered_signal_bf_inter = filtered(checked_and_filtered_indices);
    t_checked_bf_inter = t(checked_indices); 
    signal_checked_bf_inter = signal(checked_indices);  
    
    S1_time = t_checked_bf_inter(fs+1);
    S2_time = t_checked_bf_inter(fs+1+min_diff_in_signal);
    
    t_checked = t_checked_bf_inter;
   
    signal_checked = signal_checked_bf_inter;
    checked_and_filtered_signal = checked_and_filtered_signal_bf_inter

    smp = min(find(t_checked>= -0.200)) : max(find(t_checked<0));
    
    checked_and_filtered_signal =checked_and_filtered_signal - mean(checked_and_filtered_signal(smp));
    signal_checked = signal_checked - mean(signal_checked(smp));
   
    figure(1)
    yline(0, 'k', 'LineWidth', 1);  hold on
    plot(t_checked, signal_checked(1:length(t_checked)), 'k');
    plot(t_checked, checked_and_filtered_signal(1:length(t_checked)), 'g', 'LineWidth', 1); 
    
    s1_s2_diff = S2_time - S1_time;
    
    gating_min_p50_area = 0.030;
    gating_max_p50_area = 0.080;
    gated_min_p50_area = s1_s2_diff + 0.030;
    gated_max_p50_area = s1_s2_diff + 0.080;
    
    % xline([gating_min_p50_area gating_max_p50_area gated_min_p50_area gated_max_p50_area ],'b',{' gating P50 area',' ','gated P50 area ',' '})
    earlier_than_gating_p_ind = find(t_checked <= gating_max_p50_area);
    later_than_gating_p_ind = find(t_checked >= gating_min_p50_area);
    
    % indices of time period, in which P50 after gating stimulus is expected
    gating_p_area_indices = intersect( later_than_gating_p_ind, earlier_than_gating_p_ind); 
    
    [pks_gating_filtered, locs_rel_gating_filtered]=findpeaks(checked_and_filtered_signal(gating_p_area_indices));
    [pks_gating_un, locs_rel_gating_un]=findpeaks(signal_checked(gating_p_area_indices));
    
    gating_p50_filtered_val = find_p50(pks_gating_filtered,checked_and_filtered_signal, t_checked,1);
    gating_p50_filtered_ind = find(checked_and_filtered_signal == gating_p50_filtered_val); % indice of gating P50 (filtered signal)
    
    lesser_than_gated_p_ind = find(t_checked <=gated_max_p50_area);
    bigger_than_gated_p_ind = find(t_checked >= gated_min_p50_area);
    gated_p_area_indices = intersect( bigger_than_gated_p_ind,lesser_than_gated_p_ind);%indices of time area, in which p50 after gated stimulus is expected
    
    [pks_gated_filtered, locs_rel_gated_filtered]=findpeaks(checked_and_filtered_signal(gated_p_area_indices));
    [pks_gated_un, locs_rel_gated_un]=findpeaks(signal_checked(gated_p_area_indices));
    
    gated_p50_filtered_val = find_p50_gated(gating_p50_filtered_val,pks_gated_filtered,checked_and_filtered_signal,t_checked,s1_s2_diff); 
    gated_p50_filtered_ind = find(checked_and_filtered_signal == gated_p50_filtered_val); % indice of gated P50 (filtered signal)
    
    % xline([t_checked(gating_p50_unfilt_ind) t_checked(gated_p50_unfilt_ind) ], 'r')
    
    [~, ind_S1] = min(abs(t_checked));
    [~, ind_S2] = min(abs(t_checked - s1_s2_diff));
    
    hold off
    xlabel('$t$ [s]');  ylabel('EEG [uV]')
    grid;  grid minor 
    title_concat = ['Patient ' num2str(patient_index) ', channel: ' EEG.chanlocs(channel).labels ', ${\rm S2}-{\rm S1}$:\ ' num2str(s1_s2_diff) '~s'];
    title(title_concat)
    set(gca, 'FontSize', 20);  xlim([-0.2 0.8]); ylim([-10 10]);
    fontsize(16,'points');
    scr_size = get(0,'ScreenSize');
    set(gcf,'Position',floor([scr_size(1)/1.1, scr_size(2)/1.1, scr_size(3)/1.1, scr_size(4)/1.1]))
    xline([t_checked(ind_S1), t_checked(ind_S2)], 'r', {'S1','S2'}, 'LineWidth',1);
    xline([gating_min_p50_area gating_max_p50_area gated_min_p50_area gated_max_p50_area ], 'b', {' gating P50 area',' ','gated P50 area ',' '},'LineWidth', 2)
    xline([t_checked(gated_p50_filtered_ind) t_checked(gating_p50_filtered_ind)], 'm','LineWidth',1);
    legend('unfiltered signal','filtered signal after BL correction','','','','','','','identified P50 for filtered signal','Location','southeast');
    xticklabels(strrep(xticklabels, '-', '$-$'));  yticklabels(strrep(yticklabels, '-', '$-$'));  % Important for proper minuses.
    set(gcf, 'Renderer', 'painters');

    %% fwhm and negative peaks for P-P amplitude calculation
    
    curr_ind=gating_p50_filtered_ind;
    ii=0;
    
    while(ii < fs * 3)
        prev_ind = curr_ind - 1;
        curr = checked_and_filtered_signal(curr_ind);
        prev = checked_and_filtered_signal(prev_ind);
        if(prev >= curr)
            break;
        end
        curr_ind = curr_ind - 1;
        ii = ii + 1;
    end
    first_neg_before_p50_gating_ind=curr_ind;
    
    curr_ind_gated=gated_p50_filtered_ind;
    ii = 0;
    
    while(ii < fs * 3)
        prev_ind_gated = curr_ind_gated - 1;
        curr_gated = checked_and_filtered_signal(curr_ind_gated);
        prev_gated = checked_and_filtered_signal(prev_ind_gated);
        if(prev_gated > curr_gated)
            break;
        end
        curr_ind_gated = curr_ind_gated-1;
        ii = ii + 1;
    end
    first_neg_before_p50_gated_ind = curr_ind_gated;
    
    curr_for_after_gating = gating_p50_filtered_ind;
    ii = 0;
    
    while(ii < fs * 3)
        next_ind_gating = curr_for_after_gating + 1;
        curr_for_after_gating_val= checked_and_filtered_signal(curr_for_after_gating);
        next_gating_val = checked_and_filtered_signal(next_ind_gating);
        if(next_gating_val > curr_for_after_gating_val)
            break;
        end
        curr_for_after_gating = curr_for_after_gating+1;
        ii = ii + 1;
    end
    first_neg_after_p50_gating_ind = curr_for_after_gating;
    
    curr_for_after_gated = gated_p50_filtered_ind;
    ii = 0;
    
    while(ii < fs * 3)
        next_ind_gated = curr_for_after_gated + 1;
        curr_for_after_gated_val = checked_and_filtered_signal(curr_for_after_gated);
        next_gated_val = checked_and_filtered_signal(next_ind_gated);
        if(next_gated_val > curr_for_after_gated_val)
            break;
        end
        curr_for_after_gated = curr_for_after_gated+1;
        ii = ii + 1;
    end
    first_neg_after_p50_gated_ind = curr_for_after_gated;
    
    figure(6), clf
    subplot(1, 2, 1)
    
    plot(t_checked, checked_and_filtered_signal((1:length(t_checked))), 'b.-'), hold on;
    %xline(t_checked(gating_p50_filtered_ind));
    
    midp = gating_p50_filtered_ind ;
    neg_peak_indx = first_neg_before_p50_gating_ind;
    peak_peak_p50_gatingval = checked_and_filtered_signal(gating_p50_filtered_ind) - checked_and_filtered_signal(neg_peak_indx);%P-P
    
    [dpst5, ipst5] = min(abs(checked_and_filtered_signal(midp:first_neg_after_p50_gating_ind) - ...
                            (checked_and_filtered_signal(gating_p50_filtered_ind) - 0.5 * peak_peak_p50_gatingval))); % w połowie wartosci peak-to-pek od szczytu
    pst5 = midp - 1 + ipst5;
    [dpre5, ipre5] = min(abs(checked_and_filtered_signal(first_neg_before_p50_gating_ind:midp) - ...
                            (checked_and_filtered_signal(gating_p50_filtered_ind) - 0.5 * peak_peak_p50_gatingval)));
    pre5 = ipre5 + first_neg_before_p50_gating_ind - 1;
   
    if (checked_and_filtered_signal(first_neg_after_p50_gating_ind) > checked_and_filtered_signal(first_neg_before_p50_gating_ind))
        [~, pre_p50_pp_gating_if] = min(abs(checked_and_filtered_signal(first_neg_before_p50_gating_ind:midp) - ...
                                            checked_and_filtered_signal(pst5)));
        pre5 = pre_p50_pp_gating_if + first_neg_before_p50_gating_ind - 1;
    end
    
    fwhm_gating = t_checked(pst5) - t_checked(pre5);
    
    plot(t_checked([pre5 pst5]), checked_and_filtered_signal([pre5 pst5]), 'ro--', 'markerfacecolor', 'k')
    grid;  grid minor 
    title(strcat('Patient: ', string(patient_index), ' P50 Gating FWHM peak-to-peak'))
    xlabel('$t$ [s]');  ylabel('EEG [uV]')
    %xline(t_checked(first_neg_before_p50_gating_ind))
    yline(checked_and_filtered_signal(gating_p50_filtered_ind) - 0.5 * peak_peak_p50_gatingval, 'c', 'LineWidth', 2)
    set(gca, 'FontSize', 18); 
    xlim([t_checked(first_neg_before_p50_gating_ind - 10) t_checked(first_neg_after_p50_gating_ind + 10)]);
    fontsize(18,'points');
    xticklabels(strrep(xticklabels, '-', '$-$'));  yticklabels(strrep(yticklabels, '-', '$-$'));  % Important for proper minuses.
    hold off
    
    subplot(1,2,2)
    
    plot(t_checked,checked_and_filtered_signal(1:length(t_checked)), 'b.-'); hold on;
    % xline(t_checked(gated_p50_filtered_ind));
    
    midp_gated = gated_p50_filtered_ind;
    neg_peak_indx_gated = first_neg_before_p50_gated_ind;
    peak_peak_p50_gatedval= checked_and_filtered_signal(gated_p50_filtered_ind) - checked_and_filtered_signal(neg_peak_indx_gated); %P-P
    
    checked_and_filtered_signal_gated = checked_and_filtered_signal;
    [dpst5_gated, ipst5_gated] = min(abs(checked_and_filtered_signal_gated(midp_gated:first_neg_after_p50_gated_ind) - ...
                                        (checked_and_filtered_signal_gated(gated_p50_filtered_ind) - 0.5 * peak_peak_p50_gatedval)));
    pst5_gated_indx = midp_gated - 1 + ipst5_gated;
    [dpre5_gated, ipre5_gated] = min(abs(checked_and_filtered_signal_gated(neg_peak_indx_gated:midp_gated) - ...
                                        (checked_and_filtered_signal_gated(gated_p50_filtered_ind) - 0.5 * peak_peak_p50_gatedval)));
    pre5_gated_indx = neg_peak_indx_gated - 1 + ipre5_gated;
    
    if (checked_and_filtered_signal(first_neg_after_p50_gated_ind) > checked_and_filtered_signal(neg_peak_indx_gated))
        [~, pre_p50_pp_gated_if] = min(abs(checked_and_filtered_signal(neg_peak_indx_gated:midp_gated) - ...
                                           checked_and_filtered_signal(pst5_gated_indx)));
        pre5_gated_indx = neg_peak_indx_gated - 1 + pre_p50_pp_gated_if;
    end
    
    fwhm_gated = t_checked(pst5_gated_indx) - t_checked(pre5_gated_indx);
   
    plot(t_checked([pre5_gated_indx pst5_gated_indx]), checked_and_filtered_signal([pre5_gated_indx pst5_gated_indx]), 'ro--', 'markerfacecolor', 'k')
    grid;  grid minor 
    title('P50 Gated FWHM peak-to-peak')
    %xline(t_checked(neg_peak_indx_gated))
    xlabel('$t$ [s]');  ylabel('EEG [uV]')
    set(gca, 'FontSize', 18); 
    xlim([t_checked(first_neg_before_p50_gated_ind-10) t_checked(first_neg_after_p50_gated_ind+10)]);
    yline(checked_and_filtered_signal_gated(gated_p50_filtered_ind) - 0.5 * peak_peak_p50_gatedval, 'c', 'LineWidth', 2);
    scr_size = get(0,'ScreenSize');
    set(gcf, 'Position',floor([scr_size(1)/1.1, scr_size(2)/1.1, scr_size(3)/1.1, scr_size(4)/1.1]))
    fontsize(18,'points');
    xticklabels(strrep(xticklabels, '-', '$-$'));  yticklabels(strrep(yticklabels, '-', '$-$'));  % Important for proper minuses.
    set(gcf, 'Renderer', 'painters')
    hold off
    
    p50_gating_BL = gating_p50_filtered_val;
    p50_gated_BL = gated_p50_filtered_val;
    p50_diff_BL = p50_gating_BL - p50_gated_BL;
    p50_diff = peak_peak_p50_gatingval - peak_peak_p50_gatedval;
    
    figure(7), clf
    subplot(1, 2, 1)
    plot(t_checked, checked_and_filtered_signal(1:length(t_checked)), 'b.-'), hold on
    %xline(t_checked(gating_p50_filtered_ind));
    
    [dpst5_gating_BL, ipst5_gating_BL] = min(abs(checked_and_filtered_signal(midp:first_neg_after_p50_gating_ind) - (p50_gating_BL/2)));
    pst5_gating_indx_BL= midp-1 +ipst5_gating_BL;
    
    [dpre5_gating_BL, ipre5_gating_BL] = min(abs(checked_and_filtered_signal(neg_peak_indx:midp) - (p50_gating_BL/2)));
    pre5_gating_indx_BL =neg_peak_indx - 1 + ipre5_gating_BL;
    
    if (checked_and_filtered_signal(pre5_gating_indx_BL) - (p50_gating_BL/2) > 0.05 * (p50_gating_BL/2))
        pre_p50_valley = true;
    else
        pre_p50_valley = false;
    end
    
    if (checked_and_filtered_signal(pst5_gating_indx_BL) - (p50_gating_BL/2) > 0.05 * (p50_gating_BL/2))
        post_p50_valley = true;
    else
        post_p50_valley = false;
    end
    
    if (pre_p50_valley | post_p50_valley)
        if  checked_and_filtered_signal(pre5_gating_indx_BL) > checked_and_filtered_signal(pst5_gating_indx_BL)
            [~, post_p50_i] = min(abs(checked_and_filtered_signal(midp:first_neg_after_p50_gating_ind) - ...
                                      checked_and_filtered_signal(pre5_gating_indx_BL)));
            pst5_gating_indx_BL = midp-1 + post_p50_i;
        else
            [~, pre_p50_i] = min(abs(checked_and_filtered_signal(neg_peak_indx:midp) - ...
                                     checked_and_filtered_signal(pst5_gating_indx_BL)));
            pre5_gating_indx_BL = neg_peak_indx - 1 + pre_p50_i;
        end
    end
    
    fwhm_gating_BL = t_checked(pst5_gating_indx_BL) - t_checked(pre5_gating_indx_BL);
    
    plot(t_checked([pre5_gating_indx_BL pst5_gating_indx_BL]), checked_and_filtered_signal([pre5_gating_indx_BL pst5_gating_indx_BL]), 'ro--', 'markerfacecolor', 'k')
    grid;  grid minor 
    title(strcat('Patient: ', string(patient_index),'  ',' P50 Gating FWHM bl'))
    xlabel('$t$ [s]');  ylabel('EEG [uV]')
    set(gca, 'FontSize', 18); 
    xlim([t_checked(first_neg_before_p50_gating_ind - 10) t_checked(first_neg_after_p50_gating_ind + 10)]);
    yline(p50_gating_BL/2, 'c', 'LineWidth', 2);
    fontsize(18, 'points');
    xticklabels(strrep(xticklabels, '-', '$-$'));  yticklabels(strrep(yticklabels, '-', '$-$'));  % Important for proper minuses.
    hold off
    
    subplot(1,2,2)
    
    plot(t_checked, checked_and_filtered_signal(1:length(t_checked)), 'b.-'), hold on
    %xline(t_checked(gated_p50_filtered_ind));
    
    [dpst5_gated_BL, ipst5_gated_BL] = min(abs(checked_and_filtered_signal(midp_gated:first_neg_after_p50_gated_ind) - (p50_gated_BL / 2)));
    pst5_gated_indx_BL = midp_gated - 1 + ipst5_gated_BL;
    [dpre5_gated_BL, ipre5_gated_BL] = min(abs(checked_and_filtered_signal(neg_peak_indx_gated:midp_gated) - (p50_gated_BL / 2)));
    pre5_gated_indx_BL = neg_peak_indx_gated - 1 + ipre5_gated_BL;
    
    if (checked_and_filtered_signal(pre5_gated_indx_BL) - (p50_gated_BL / 2) > 0.05 * (p50_gated_BL / 2))
        pre_p50_gated_valley = true;
    else
        pre_p50_gated_valley = false;
    end
    
    if (checked_and_filtered_signal(pst5_gated_indx_BL) - (p50_gated_BL / 2) > 0.05 * (p50_gated_BL / 2))
        post_p50_gated_valley = true;
    else
        post_p50_gated_valley = false;
    end
    
    if (pre_p50_gated_valley | post_p50_gated_valley)
        if  checked_and_filtered_signal(pre5_gated_indx_BL) > checked_and_filtered_signal(pst5_gated_indx_BL)
            [~, post_p50_i] = min(abs(checked_and_filtered_signal(midp_gated:first_neg_after_p50_gated_ind) - ...
                                      checked_and_filtered_signal(pre5_gated_indx_BL)));
            pst5_gated_indx_BL = midp_gated-1 + post_p50_i;
        else
            [~, pre_p50_i] = min(abs(checked_and_filtered_signal(neg_peak_indx_gated:midp_gated) - ...
                                     checked_and_filtered_signal(pst5_gated_indx_BL)));
            pre5_gated_indx_BL = neg_peak_indx_gated - 1 + pre_p50_i;
        end
    end
    
    fwhm_gated_BL = t_checked(pst5_gated_indx_BL) - t_checked(pre5_gated_indx_BL);
    plot(t_checked([pre5_gated_indx_BL pst5_gated_indx_BL]), checked_and_filtered_signal([pre5_gated_indx_BL pst5_gated_indx_BL]), 'ro--', 'markerfacecolor', 'k')
    grid;  grid minor 
    title('P50 Gated FWHM bl')
    xlabel('$t$ [s]');  ylabel('EEG [uV]')
    set(gca, 'FontSize', 18); 
    xlim([t_checked(first_neg_before_p50_gated_ind - 10) t_checked(first_neg_after_p50_gated_ind + 10)]);
    yline(p50_gated_BL/2, 'c', 'LineWidth', 2);
    fontsize(18, 'points');
    scr_size = get(0, 'ScreenSize');
    set(gcf, 'Position', floor([scr_size(1)/1.1, scr_size(2)/1.1, scr_size(3)/1.1, scr_size(4)/1.1]))
    xticklabels(strrep(xticklabels, '-', '$-$'));  yticklabels(strrep(yticklabels, '-', '$-$'));  % Important for proper minuses.
    set(gcf, 'Renderer', 'painters')
    title2save =strcat('AN_ostateczny','Patient_',string(patient_index),'_fwhm_bl', '.png');
    exportgraphics(gcf, title2save)
    hold off
    
    product_gating_P_P = peak_peak_p50_gatingval * fwhm_gating;
    product_gating_BL = p50_gating_BL * fwhm_gating_BL;
    product_gated_P_P = peak_peak_p50_gatedval * fwhm_gated;
    product_gated_BL = p50_gated_BL * fwhm_gated_BL;
    diff_P_P_product= product_gating_P_P - product_gated_P_P;
    diff_BL_product = product_gating_BL - product_gated_BL;
    fwhm_PP_diff = fwhm_gating - fwhm_gated ;
    fwhm_BL_diff = fwhm_gating_BL - fwhm_gated_BL;
    slope_gating = (peak_peak_p50_gatingval) / (t_checked(gating_p50_filtered_ind) - t_checked(first_neg_before_p50_gating_ind));
    slope_gated  = (peak_peak_p50_gatedval)  / (t_checked(gated_p50_filtered_ind)  - t_checked(first_neg_before_p50_gated_ind));
    fwhm_pp_quotient = fwhm_gated / fwhm_gating;
    fwhm_bl_quotient = fwhm_gated_BL / fwhm_gating_BL;
    
    gating_ratio_pp = peak_peak_p50_gatedval / peak_peak_p50_gatingval;
    gating_ratio_bl = p50_gated_BL / p50_gating_BL;
    p50_gating_latency = t_checked(gating_p50_filtered_ind);
    p50_gated_latency  = t_checked(gated_p50_filtered_ind);

%% P50 base width
% The higher of the two troughs around P50 is one end of the base.
% The other end is the sample closest to that level on the other side of the peak.

% S1 (gating)
if (checked_and_filtered_signal(first_neg_before_p50_gating_ind) > checked_and_filtered_signal(first_neg_after_p50_gating_ind))
    beginning_of_base_width_gating_ind = first_neg_before_p50_gating_ind;
    [~, end_of_base_width_ind_gating_precalc] = min(abs(checked_and_filtered_signal(midp:first_neg_after_p50_gating_ind) - ...
                                                        checked_and_filtered_signal(first_neg_before_p50_gating_ind)));
    end_of_base_width_ind_gating = midp - 1 + end_of_base_width_ind_gating_precalc;
else
    beginning_of_base_width_gating_ind = first_neg_after_p50_gating_ind;
    [~, end_of_base_width_ind_gating_precalc] = min(abs(checked_and_filtered_signal(first_neg_before_p50_gating_ind:midp) - ...
        checked_and_filtered_signal(first_neg_after_p50_gating_ind)));
    end_of_base_width_ind_gating = first_neg_before_p50_gating_ind - 1 + end_of_base_width_ind_gating_precalc;
end
base_width_gating = abs(t_checked(beginning_of_base_width_gating_ind) - t_checked(end_of_base_width_ind_gating));

% S2 (gated)
if (checked_and_filtered_signal(neg_peak_indx_gated) > checked_and_filtered_signal(first_neg_after_p50_gated_ind))
    beginning_of_base_width_gated_ind = neg_peak_indx_gated;
    [~, end_of_base_width_ind_gated_precalc] = min(abs(checked_and_filtered_signal(midp_gated:first_neg_after_p50_gated_ind) - ...
                                                       checked_and_filtered_signal(neg_peak_indx_gated)));
    end_of_base_width_ind_gated = midp_gated - 1 + end_of_base_width_ind_gated_precalc;
else
    beginning_of_base_width_gated_ind = first_neg_after_p50_gated_ind;
    [~,end_of_base_width_ind_gated_precalc] = min(abs(checked_and_filtered_signal(neg_peak_indx_gated:midp_gated) - ...
                                                      checked_and_filtered_signal(first_neg_after_p50_gated_ind)));
    end_of_base_width_ind_gated = neg_peak_indx_gated-1+end_of_base_width_ind_gated_precalc;
end
base_width_gated = abs(t_checked(beginning_of_base_width_gated_ind) - t_checked(end_of_base_width_ind_gated));

% Base width x peak-to-peak amplitude
base_width_gating_x_pp_gating_val = peak_peak_p50_gatingval * base_width_gating;
base_width_gated_x_pp_gated_val = peak_peak_p50_gatedval * base_width_gated;

figure(8), clf
subplot(1, 2, 1)
plot(t_checked, checked_and_filtered_signal(1:length(t_checked)), 'b.-'); hold on;
plot(t_checked([beginning_of_base_width_gating_ind end_of_base_width_ind_gating]), checked_and_filtered_signal([beginning_of_base_width_gating_ind end_of_base_width_ind_gating]), 'mo--', 'markerfacecolor', 'k')
grid; grid minor
title(strcat('Patient: ', string(patient_index),' P50 Gating base width'))
xlabel('$t$ [s]'); ylabel('EEG [uV]')
set(gca, 'FontSize', 18);
xlim([t_checked(first_neg_before_p50_gating_ind - 10) t_checked(first_neg_after_p50_gating_ind + 10)]);
xticklabels(strrep(xticklabels, '-', '$-$')); yticklabels(strrep(yticklabels, '-', '$-$'));
hold off
subplot(1, 2, 2)
plot(t_checked, checked_and_filtered_signal(1:length(t_checked)), 'b.-'); hold on;
plot(t_checked([beginning_of_base_width_gated_ind end_of_base_width_ind_gated]), checked_and_filtered_signal([beginning_of_base_width_gated_ind end_of_base_width_ind_gated]), 'mo--', 'markerfacecolor', 'k')
grid; grid minor
title('P50 Gated base width')
xlabel('$t$ [s]'); ylabel('EEG [uV]')
set(gca, 'FontSize', 18);
xlim([t_checked(first_neg_before_p50_gated_ind - 10) t_checked(first_neg_after_p50_gated_ind + 10)]);
xticklabels(strrep(xticklabels, '-', '$-$')); yticklabels(strrep(yticklabels, '-', '$-$'));
hold off
set(gcf, 'Position', floor([scr_size(1)/1.1, scr_size(2)/1.1, scr_size(3)/1.1, scr_size(4)/1.1]))
exportgraphics(gcf, strcat('AN_ostateczny', 'Patient_', string(patient_index), '_base_width', '.png'))
