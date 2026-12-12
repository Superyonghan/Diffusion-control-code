function c = section_config
% Edit physical normalization and plotting settings here.
c.folder = fileparts(mfilename('fullpath'));
c.sectionFolder = fileparts(fileparts(c.folder));
[~, sectionName, sectionSuffix] = fileparts(c.sectionFolder);
c.section = [sectionName sectionSuffix];
c.ids = [0 300 900]; c.labels = {'0','0.5','1.5'};
c.rho = 1500; c.diameter = 1.45e-3; c.qA = 5e5;
c.Qref_J = c.rho * (2*pi/6*c.diameter^3) * c.qA;
c.maxTime = 15;
c.colors = [17 17 17;230 134 19;214 39 40]/255;
c.markers = {'o','d','s'}; c.lines = {'-',':','--'};
switch c.section
    case '4.1', c.msMax=0.06; c.qMax=0.03; c.qStep=0.01;
    case '4.2', c.msMax=1; c.qMax=0.5; c.qStep=0.1;
    case '4.3', c.msMax=0.6; c.qMax=0.3; c.qStep=0.1;
    case '4.4', c.msMax=1; c.qMax=0.5; c.qStep=0.1;
    otherwise, error('Unknown section: %s',c.section);
end
end
