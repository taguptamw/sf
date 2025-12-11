function T = combine_lines(sArr)
    T = struct2table(sArr, "RowNames", [sArr.id]);
end