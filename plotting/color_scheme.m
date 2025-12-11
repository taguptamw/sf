function scheme = color_scheme(name)

if nargin<1
    name="default";
end

schemes = struct;

schemes.default = colororder();
schemes.stata_colorblind_fill = [
                            140, 183, 214;
                            225, 177, 135;
                            146, 205, 186;
                            223, 190, 210;
                            237, 208, 139;
                            181, 217, 241;
                            247, 242, 171]/255;
schemes.stata_colorblind = [...
                            48, 112, 173;
                            203, 116, 51;
                            81, 167, 134;
                            203, 149, 181;
                            220, 165, 58;
                            114, 180, 228;
                            240, 233, 121]/255;

if ~isfield(schemes,name)
    warning("Scheme doesn't exist. Using default.");
    scheme = schemes.default;
else
    scheme = schemes.(name);
end
