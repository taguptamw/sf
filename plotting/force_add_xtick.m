function force_add_xtick(ax, pos, label)
    % Get current ticks and labels
    xticks_current = xticks;
    xticklabels_current = xticklabels;
    
    % Define new custom tick and label
    new_tick = pos; % Position of new tick
    new_label = label; % Custom label for the new tick
    
    % Add new tick and label to the existing ones
    [~, idx] = setdiff(xticks_current, new_tick,'stable');
    xticks_new = [xticks_current(idx), new_tick];
    xticklabels_new = [xticklabels_current(idx); {new_label}];
    
    % Set the updated ticks and labels
    xticks(ax, xticks_new);
    xticklabels(ax, xticklabels_new);
end