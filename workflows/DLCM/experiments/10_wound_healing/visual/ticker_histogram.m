%TICKER_HISTOGRAM Visualise cell stage tickers.
%   Visualise the cell stage tickers, tau, by histograms. Start and
%   end of the standard case (G1 checkpoints only); and the end state
%   of the other two cases (G1 checkpoint turned off, or both G1 and G2
%   checkpoints turned on).

% E. Blom 2025-02-10

%% (1) plot t = 0 and t = end
RGB = orderedcolors("gem");

Cmax = 4;
Dmax = 6;

load Case_iii_100S.mat
t = tiledlayout(2, 2, 'tilespacing', 'none', 'padding', 'tight');
nexttile
histogram('BinEdges', Cmax+1 + (0:1:Dmax+1) - 0.5, 'BinCounts', ...
  sum(g_counts(:,:,1),2), 'facecolor', RGB(5,:), ...
  'normalization', 'percentage')
hold on
histogram('BinEdges', (0:1:Cmax+1)-0.5, 'BinCounts', ...
  sum(r_counts(:,:,1),2), 'facecolor', RGB(2,:), ...
  'normalization', 'percentage')

text(9,+27,0, "$t = 0$h", 'interpreter','latex')
text(4,27,0, "$iii)$", 'Interpreter','latex')
%xlabel('$\tau$', 'interpreter', 'latex')
ylabel('\%', 'interpreter', 'latex')
legend('m', 'g', 'interpreter', 'latex')
set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
set(gca,'TickLabelInterpreter', 'latex');
axis([-1 12 0 30])

nexttile
histogram('BinEdges', Cmax+1 + (0:1:Dmax+1) - 0.5, 'BinCounts', ...
  sum(g_counts(:,:,end),2), 'facecolor', RGB(5,:), ...
  'normalization', 'percentage')
hold on
histogram('BinEdges', (0:1:Cmax+1) - 0.5, 'BinCounts', ...
  sum(r_counts(:,:,end),2), 'facecolor', RGB(2,:), ...
  'normalization', 'percentage')

text(9,+27,0, "$t = 12$h", 'Interpreter','latex')
text(1,27,0, "$iii)$", 'Interpreter','latex')
%xlabel('$\tau$', 'interpreter', 'latex')
%legend('G2', 'G1', 'interpreter', 'latex')
axis([-1 12 0 30])
set(gca,'YTick',[])

set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
set(gca,'TickLabelInterpreter', 'latex');

%% (2) plot two different cases at t = end
RGB = orderedcolors("gem");

Cmax = 4;
Dmax = 6;

load Case_i_100S.mat
nexttile
histogram('BinEdges', Cmax+1 + (0:1:Dmax+1) - 0.5, 'BinCounts', ...
  sum(g_counts(:,:,end),2), 'facecolor', RGB(5,:), ...
  'normalization', 'percentage')
hold on
histogram('BinEdges', (0:1:Cmax+1)-0.5, 'BinCounts', ...
  sum(r_counts(:,:,end),2), 'facecolor', RGB(2,:), ...
  'normalization', 'percentage')

text(9,+27,0, "$t = 12$h", 'interpreter','latex')
xlabel('$\tau$', 'interpreter', 'latex')
ylabel('\%', 'interpreter', 'latex')
%legend('m', 'g', 'interpreter', 'latex')
set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
set(gca,'TickLabelInterpreter', 'latex');
yticks([0 10 20])
axis([-1 12 0 30])
text(0,27,0, "$i)$", 'Interpreter','latex')

Cmax = 4;
Dmax = 6;

load Case_ii_100S.mat
nexttile
histogram('BinEdges', Cmax+1 + (0:1:Dmax+1) - 0.5, 'BinCounts', ...
  sum(g_counts(:,:,end),2), 'facecolor', RGB(5,:), ...
  'normalization', 'percentage')
hold on
histogram('BinEdges', (0:1:Cmax+1) - 0.5, 'BinCounts', ...
  sum(r_counts(:,:,end),2), 'facecolor', RGB(2,:), ...
  'normalization', 'percentage')

text(9,+27,0, "$t = 12$h", 'Interpreter','latex')
xlabel('$\tau$', 'interpreter', 'latex')
%legend('G2', 'G1', 'interpreter', 'latex')
axis([-1 12 0 30])
set(gca,'YTick',[])
text(1,27,0, "$ii)$", 'Interpreter','latex')

set(gcf,'PaperPositionMode','auto');
set(gcf,'Position',[100 100 400 250]);
set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
set(gca,'TickLabelInterpreter', 'latex');
