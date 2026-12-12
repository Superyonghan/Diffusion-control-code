"""Shared article figure styling. Applied at export to all six categories.

Single panels: 8 x 6.4 inches; labels 30 pt, ticks 24 pt; data lines
3.2 pt and frame 2.0 pt. Every main legend is 28 pt bold with labelspacing=0.12, including multi-panel figures.
Original data, sampling, axis scales and curve definitions are unchanged.
"""
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.text import Text
from matplotlib.legend import Legend

_original_savefig = Figure.savefig

def restyle(fig):
    if getattr(fig, '_article_styled', False):
        return
    fig._article_styled = True
    mpl.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral'],
        'mathtext.fontset':'stix','mathtext.default':'it','font.weight':'normal',
        'axes.labelweight':'normal','pdf.fonttype':42,'ps.fonttype':42})
    # InsetAxes created by axes_grid1 carry an axes locator.
    main = [ax for ax in fig.axes if ax.get_axes_locator() is None]
    multi = len(main)>1
    if not multi:
        fig.set_size_inches(8,6.4)
        fig.subplots_adjust(left=.16,right=.975,bottom=.17,top=.97)
    elif len(main)==3 and fig.get_figwidth()>fig.get_figheight()*1.6:
        fig.set_size_inches(20,6.4)
        fig.subplots_adjust(left=.065,right=.985,bottom=.18,top=.94,wspace=.28)
    elif len(main)==3:
        fig.set_size_inches(8.5,11.5)
        fig.subplots_adjust(left=.18,right=.975,bottom=.10,top=.97,hspace=.15)
    else:
        fig.set_size_inches(14.5,6.4)
        fig.subplots_adjust(left=.085,right=.985,bottom=.18,top=.96,wspace=.25)
    for text in fig.findobj(Text):
        text.set_fontfamily('STIXGeneral')
        text.set_fontweight('normal')
        text.set_math_fontfamily('stix')
    for ax in fig.axes:
        inset=ax not in main
        label=16 if inset else 30
        tick=13 if inset else 24
        for spine in ax.spines.values():spine.set_linewidth(1.4 if inset else 2.0)
        ax.grid(False)
        ax.tick_params(which='both',direction='in',top=False,right=False,labelsize=tick,
                       width=1.2 if inset else 1.6)
        ax.tick_params(which='major',length=4 if inset else 7)
        ax.tick_params(which='minor',length=2.5 if inset else 4)
        ax.xaxis.label.set_fontsize(label);ax.yaxis.label.set_fontsize(label)
        ax.xaxis.labelpad=4 if inset else 8;ax.yaxis.labelpad=5 if inset else 10
        for line in ax.lines:
            line.set_linewidth(2.0 if inset else 3.2)
            if line.get_marker() not in ('None','none','',' ',None):
                if line.get_gid() == 'ygb-large-marker' and not inset:
                    line.set_markersize(max(line.get_markersize(), 13))
                    line.set_markeredgewidth(max(line.get_markeredgewidth(), 2.3))
                else:
                    line.set_markersize(6 if inset else 9)
                    line.set_markeredgewidth(1.4 if inset else 1.8)
        if not inset:
            from matplotlib.ticker import MultipleLocator
            if abs(ax.get_xlim()[1]-15)<1e-6:
                ax.xaxis.set_major_locator(MultipleLocator(3))
            handles,labels=ax.get_legend_handles_labels()
            if 'No Marangoni' in labels and len(labels)==4:
                ax.legend(handles,labels,loc='upper left',ncol=1,fontsize=18 if multi else 20,
                          handlelength=2.3,labelspacing=.35,handletextpad=.6)
        for legend in [x for x in ax.get_children() if isinstance(x,Legend)]:
            if inset:
                legend.remove()
                continue
            old_labels=[t.get_text() for t in legend.get_texts()]
            labels=[{'Level 9':r'$r/\Delta x_{\min}=64$',
                     'Level 10':r'$r/\Delta x_{\min}=128$',
                     'Level 11':r'$r/\Delta x_{\min}=256$',
                     'Analytical solution':'Analytical',
                     'Present simulation':'Present simulation',
                     'Thermal Marangoni':'Thermal',
                     'Solutal Marangoni':'Solutal',
                     'Thermal + solutal':'Both'}.get(t,t) for t in old_labels]
            handles=legend.legend_handles
            loc=legend._loc
            ncol=legend._ncols
            anchor=None
            if multi and len(main)==3 and fig.get_figheight()>fig.get_figwidth():
                loc='lower left';anchor=(.01,1.04)
            if 'No Marangoni' in labels:
                loc='upper left';ncol=1
            if ax.get_ylabel()==r'$Y_i$' and 'Analytical' in labels:
                loc='center right';anchor=(.99,.50)
            # Rebuild at the final font size so spacing and handles are laid
            # out consistently (changing Text sizes alone leaves old geometry).
            legend.remove()
            flame_legend = 'Poinsot and Veynante (2005)' in labels
            legend_size = (14 if multi else 16) if flame_legend else 28
            if flame_legend:
                loc='lower left';anchor=None
            kwargs=dict(loc=loc,ncol=ncol,frameon=False,
                        prop={'family':'STIXGeneral','weight':'bold','size':legend_size},
                        handlelength=1.25 if flame_legend else 1.65,
                        handletextpad=.28 if flame_legend else .40,
                        labelspacing=.08 if flame_legend else .12,
                        columnspacing=.75,borderaxespad=.30,borderpad=.15)
            if anchor is not None:kwargs['bbox_to_anchor']=anchor
            fresh=Legend(ax,handles,labels,**kwargs)
            fresh.set_clip_on(False)
            fresh.set_in_layout(True)
            ax.add_artist(fresh)
            ygb_legend = any(('alpha_l' in label or
                              'Present simulation' in label or
                              'Saini et al.' in label)
                             for label in labels)
            for line in fresh.get_lines():
                line.set_linewidth(3.2)
                line.set_markersize(13 if ygb_legend else 9)
        for text in ax.texts:
            if text.get_text().strip() in ['(a)','(b)','(c)']:
                text.set_fontsize(22)
                if multi and len(main)==3 and fig.get_figheight()>fig.get_figwidth():
                    text.set_position((-.10,1.03))
                    text.set_verticalalignment('bottom')

def _save(fig,filename,*args,**kwargs):
    restyle(fig)
    kwargs.update(dpi=600,bbox_inches='tight',pad_inches=.10,facecolor='white')
    result=_original_savefig(fig,filename,*args,**kwargs)
    # Ensure every PNG has a vector PDF, including the grid-level figure.
    from pathlib import Path
    if isinstance(filename,(str,Path)) and Path(filename).suffix.lower()=='.png':
        _original_savefig(fig,Path(filename).with_suffix('.pdf'),**kwargs)
    return result

def install():
    Figure.savefig=_save
