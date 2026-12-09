function txt = describeParams(s, names)
%DESCRIBEPARAMS "field=value ..." text of selected struct fields, for summary tables.
    parts = strings(1, numel(names)); % one piece of text per field
    for f = 1:numel(names) % build "name=value"
        parts(f) = names{f} + "=" + string(s.(names{f}));
    end
    txt = strjoin(parts, ' '); % join them with spaces
end
