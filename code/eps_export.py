"""Vector EPS export with partial alpha pre-blended against a white background.
EPS has no partial-opacity support. Preserve PDF/PNG artists after the export.
"""
from copy import deepcopy
import numpy as np
from matplotlib import colors
from matplotlib.collections import Collection
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.text import Text

def _opaque(value, alpha=None, fallback=None):
    if isinstance(value,str) and value=='auto': value=fallback
    rgba=np.array(colors.to_rgba(value),dtype=float)
    a=rgba[3] if alpha is None else alpha
    if rgba[3]==0:return (0,0,0,0) # 'none' remains unpainted
    return tuple(rgba[:3]*a+(1-a))+(1.,)

def _opaque_array(values):
    values=np.asarray(values).copy()
    if not values.size:return values
    a=values[:,3].copy();nz=a>0
    values[nz,:3]=values[nz,:3]*a[nz,None]+1-a[nz,None]
    values[nz,3]=1
    return values

def save_eps(fig,path,preview_pdf=None):
    """Write a vector EPS; optionally also write the flattened PDF used in QA."""
    restore=[];seen=set()
    try:
        for artist in fig.findobj():
            if id(artist) in seen:continue
            seen.add(id(artist));alpha=artist.get_alpha()
            if isinstance(artist,Collection):
                fc=artist.get_facecolors().copy();ec=artist.get_edgecolors().copy()
                restore.append((artist,'collection',(alpha,fc,ec)))
                artist.set_alpha(None);artist.set_facecolors(_opaque_array(fc));artist.set_edgecolors(_opaque_array(ec))
            elif isinstance(artist,Patch):
                fc=artist.get_facecolor();ec=artist.get_edgecolor()
                restore.append((artist,'patch',(alpha,deepcopy(getattr(artist,'_original_facecolor',fc)),deepcopy(getattr(artist,'_original_edgecolor',ec)))))
                artist.set_alpha(None);artist.set_facecolor(_opaque(fc));artist.set_edgecolor(_opaque(ec))
            elif isinstance(artist,Line2D):
                col=artist.get_color();mf=artist.get_markerfacecolor();me=artist.get_markeredgecolor();ma=artist.get_markerfacecoloralt()
                restore.append((artist,'line',(alpha,col,mf,me,ma)))
                artist.set_alpha(None);artist.set_color(_opaque(col,alpha));artist.set_markerfacecolor(_opaque(mf,alpha,col));artist.set_markeredgecolor(_opaque(me,alpha,col));artist.set_markerfacecoloralt(_opaque(ma,alpha,col))
            elif isinstance(artist,Text):
                col=artist.get_color();restore.append((artist,'text',(alpha,col)))
                artist.set_alpha(None);artist.set_color(_opaque(col,alpha))
        fig.savefig(path,format='eps',bbox_inches='tight',facecolor='white')
        if preview_pdf is not None:fig.savefig(preview_pdf,format='pdf',bbox_inches='tight',facecolor='white')
    finally:
        for a,kind,state in reversed(restore):
            alpha,*v=state
            if kind=='collection':a.set_facecolors(v[0]);a.set_edgecolors(v[1])
            elif kind=='patch':a.set_facecolor(v[0]);a.set_edgecolor(v[1])
            elif kind=='line':a.set_color(v[0]);a.set_markerfacecolor(v[1]);a.set_markeredgecolor(v[2]);a.set_markerfacecoloralt(v[3])
            elif kind=='text':a.set_color(v[0])
            a.set_alpha(alpha)
