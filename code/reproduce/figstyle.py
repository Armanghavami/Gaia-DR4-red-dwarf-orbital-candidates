import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9.5,'axes.titlesize':10,'axes.labelsize':9.5,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8.5,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#444','axes.linewidth':0.8,'xtick.direction':'out','ytick.direction':'out',
 'savefig.dpi':220,'figure.dpi':110,'font.family':'DejaVu Sans','axes.titlelocation':'left','axes.titleweight':'bold','legend.frameon':False})
BLUE='#2a6fdb'; ORANGE='#e07b20'; INK='#1f1f1f'; GREY='#8a8a8a'; RED='#c0392b'; LIGHT='#d9d9d9'
def plab(ax,s): ax.text(-0.13,1.04,s,transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom')
