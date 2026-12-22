"""Generate aligned slide and density views, with reproducible QC fields."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analysis import OUT, SLIDE, TILE, field, np, openslide

def plot(s):
    rows = np.genfromtxt(OUT/'tiles.csv', delimiter=',', names=True)
    mask = rows['mm2'] >= .03
    z = np.where(mask, rows['density'], np.nan).reshape(-1,len(set(rows['x'])))
    valid = rows[mask]
    valid = valid[np.argsort(valid['density'])]
    print(len(valid),np.percentile(valid['density'],[10,50,90]))
    fig = plt.figure(figsize=(13,9),layout='constrained')
    grid = fig.add_gridspec(2, 6, height_ratios=[1,1.05])
    left, right = fig.add_subplot(grid[0,:3]), fig.add_subplot(grid[0,3:])
    fig.suptitle("Melanoma   /   Nuclear candidate density", fontsize=21,weight='bold',color='#173349')
    left.imshow(s.get_thumbnail((1400,1000)),extent=(0,s.dimensions[0],s.dimensions[1],0))
    left.set_title('TCGA-HR-A5NC   •   H&E overview')
    right.set_title('Candidates per mm² of segmented tissue')
    heat = right.imshow(z,cmap='viridis',vmin=0,interpolation='nearest')
    fig.colorbar(heat,ax=right,shrink=.72)
    for ax in (left,right):
        ax.axis('off')
    for k,q in enumerate([.1,.5,.9]):
        row = valid[round((len(valid)-1)*q)]
        x,y = int(row['x']),int(row['y'])
        ax = fig.add_subplot(grid[1,k*2:k*2+2])
        rgb, tissue, p = field(s,x,y)
        ax.imshow(rgb)
        ax.scatter(p[:,1],p[:,0],s=12,edgecolors='#00ffea',facecolors='none',linewidths=.65)
        if not tissue.all():
            ax.contour(tissue, levels=[.5],colors='yellow',linewidths=.55)
        ax.axis('off')
        label = 'ABC'[k]
        ax.set_title(f"{label}    •    P{q*100:.0f}    /    {row['density']:,.0f} per mm²")
        for a,i,j in [(left,x+256,y+256),(right,x/TILE,y/TILE)]:
            a.text(i,j,label,ha='center',va='center',color='white',weight='bold',
                   bbox=dict(boxstyle='circle',facecolor='#132937',edgecolor='white'))
    fig.text(.5,.008,'Cyan circles mark detections. Yellow outlines trace tissue boundaries. Fields span 256 µm at full tile width.',ha='center',fontsize=10)
    fig.savefig(OUT/'overview.jpg',dpi=155,pil_kwargs={'quality':91})

if __name__ == '__main__':
    with openslide.OpenSlide(SLIDE) as s:
        plot(s)
