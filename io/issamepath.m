function same = issamepath(p1, p2)
    % Convert to absolute paths
    p1 = char(java.io.File(p1).getCanonicalPath());
    p2 = char(java.io.File(p2).getCanonicalPath());

    % Compare case-insensitively on Windows, case-sensitively otherwise
    if ispc
        same = strcmpi(p1, p2);
    else
        same = strcmp(p1, p2);
    end
end