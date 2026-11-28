"""Render the same midpoint gain and loss from saved meshes and optional official CT inputs."""
import argparse
import importlib
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
from PIL import Image

from replay import HERE, digest, load_meshes, panel, records, require

EXAMPLES = [('s5_05497_02497_02497_256_t4_n105', 'PHerc. 172'),
            ('s3_04494_00994_01494_512_t14_n834', 'PHerc. 332')]
METHODS = {'VC3D': 'E_MIDPOINT_SEGMENTED', 'R094': 'H_MIDPOINT_R094', 'R103': 'H_MIDPOINT_R103'}
COLORS = {'VC3D': '#007da1', 'R094': '#47a382', 'R103': '#bd5b18'}
ON_CT = {'VC3D': '#52daf8', 'R094': '#87e4b3', 'R103': '#ffaa64'}
INK = '#182c38'


def examples():
    starts, cases, _ = records()
    meshes = load_meshes(HERE / 'meshes.npz')
    result = []
    for case, scroll in EXAMPLES:
        block, start = starts[case]
        scores = {k: cases[case][m]['longest_run'] for k, m in METHODS.items()}
        geometry = {k: meshes[cases[case][m]['mesh_sha256']].astype(float) for k, m in METHODS.items()}
        result.append((case, scroll, block, start, geometry, scores))
    return result


def ct_figure(data, crops, out):
    inspect = importlib.import_module('inspect-example')
    fig = plt.figure(figsize=(12.6, 8.15), facecolor='white')
    fig.text(.057,.952,'Following one traced fibre in the CT volume', fontsize=23, color=INK, weight='bold')
    fig.text(.058,.910,'Same midpoint setting and three-row start within each pair. One gain and one loss from the 48-start panel.',
             fontsize=11,color='#415866')
    groups = [(0.746, 0.559), (0.358, 0.171)]
    for i, (case, scroll, block, start, geometry, scores) in enumerate(data):
        ct = crops[case]
        require(ct.shape == (128,)*3 and ct.dtype == np.uint8 and digest(ct) == start['crop_sha256'], case)
        top, bottom = groups[i]
        title = 'Longer run after correction' if scores['R103'] > scores['VC3D'] else 'Shorter run after correction'
        fig.text(.058, top+.093, f'{scroll}   ·   {title}', fontsize=16, weight='bold', color=INK)
        fig.text(.058, top+.057, case, fontsize=9, color='#536874', family='monospace')
        for j, arm in enumerate(('VC3D','R103')):
            ax = fig.add_axes([.060 + .228*j, bottom, .2, .168])
            grid = geometry[arm]
            rr, cc = np.meshgrid(np.linspace(2, len(grid)-1, 241), np.linspace(0, 8, 65), indexing='ij')
            pixels = inspect.sample(ct, inspect.surface_points(grid, rr, cc))
            ax.imshow(pixels.T, origin='lower', extent=[2, len(grid)-1, 0, 8], cmap='gray',
                      interpolation='nearest', aspect='auto', vmin=0, vmax=255)
            ax.set_title(f'{arm} surface  ·  {scores[arm]}/41', fontsize=10, color=COLORS[arm], loc='left', weight='bold')
            ax.set_xlabel('Mesh row', fontsize=8)
            if j==0:ax.set_ylabel('Mesh column', fontsize=8)
            ax.set_yticks([0,4,8]);ax.tick_params(labelsize=8)
        # Native and corrected meshes are intersected with exactly the same R094-defined plane.
        for j, which in enumerate(('CT section', 'CT section + meshes')):
            ax = fig.add_axes([.566+.216*j, bottom-.016, .188, .210])
            img, segments, radius = inspect.section(ct, geometry, 20)
            ax.imshow(img, origin='lower', extent=[-radius,radius,-radius,radius], cmap='gray',
                      vmin=0, vmax=255, interpolation='nearest')
            if j:
                for arm,style in [('VC3D','--'),('R103','-')]:
                    ax.add_collection(LineCollection(segments[arm],colors=ON_CT[arm],linestyles=style,linewidths=1.7))
            ax.set_title(which, fontsize=10, color=INK, loc='left')
            ax.set_xticks([-10,0,10]);ax.set_yticks([-10,0,10]);ax.tick_params(labelsize=8)
            ax.set_xlabel('Lateral (voxels)',fontsize=8)
            if not j:ax.set_ylabel('Normal (voxels)',fontsize=8)
    handles = [Line2D([0],[0],ls=s,color=COLORS[a],lw=2.2,label=a) for a,s in [('VC3D','--'),('R103','-')]]
    fig.legend(handles=handles, loc='lower left',bbox_to_anchor=(.051,.084),ncol=2,frameon=False,fontsize=10)
    fig.text(.058,.072,'Scores count consecutive reference stations within 2 voxels of a surface triangle. Sections are 30 × 30 voxels at R094 row 20.',fontsize=9,color='#415866')
    fig.text(.058,.043,'Shared grayscale 0–255. CT from Vesuvius Challenge fibre data (July 2025), including EduceLab-Scrolls for PHerc. 332. Local diagnostic image.',fontsize=8.6,color='#415866')
    fig.savefig(out, dpi=155, bbox_inches=None)
    plt.close(fig)


def geometry_gif(data, out):
    fig = plt.figure(figsize=(9.0, 4.75), dpi=105, facecolor='white')
    fig.text(.045,.93,'Two registered surface extensions',fontsize=18,weight='bold',color=INK)
    fig.text(.046,.872,'Midpoint mode. All axes in voxels, identical scale. Numbers are longest runs out of 41 stations.',fontsize=9.7,color='#415866')
    axes = []
    for i,(case, scroll, _, _, geo, scores) in enumerate(data):
        left=.045+.50*i
        fig.text(left,.782,scroll,fontsize=14,weight='bold',color=INK)
        fig.text(left,.729,f"VC3D  {scores['VC3D']}     R103  {scores['R103']}",fontsize=10.5,color=INK)
        ax=fig.add_axes([left, .115,.42,.53],projection='3d',proj_type='ortho')
        axes.append(ax)
        origin=(np.vstack([geo[a].reshape(-1,3) for a in ('VC3D','R103')]).max(axis=0)
                +np.vstack([geo[a].reshape(-1,3) for a in ('VC3D','R103')]).min(axis=0))/2
        for arm in ('VC3D','R103'):
            z,y,x=np.moveaxis(geo[arm]-origin,-1,0)
            ax.plot_wireframe(x,y,z,rstride=3,cstride=2,color=COLORS[arm],linewidth=.8,alpha=.88)
        # Both panels keep the same cubic window and orthographic projection throughout.
        half=33
        ax.set(xlim=(-half,half),ylim=(-half,half),zlim=(-half,half))
        ax.set_box_aspect((1,1,1), zoom=1.22)
        for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:
            axis.set_major_locator(MaxNLocator(3));axis.pane.set_alpha(.03)
        ax.tick_params(labelsize=6,pad=-2)
        ax.set(xlabel='x',ylabel='y',zlabel='z')
        for axis in (ax.xaxis,ax.yaxis,ax.zaxis):axis.label.set_size(7);axis.labelpad=-8
    fig.legend([Line2D([0],[0],color=COLORS[a],lw=2) for a in ('VC3D','R103')],
               ['VC3D', 'R103'],loc='lower left',bbox_to_anchor=(.04,.006),frameon=False,ncol=2,fontsize=9)
    fig.text(.41,.047,'Generated meshes in centred local coordinates.',fontsize=9,color='#415866')
    frames=[]
    for angle in np.linspace(-70, 290, 72, endpoint=False):
        for ax in axes:ax.view_init(elev=17,azim=angle)
        fig.canvas.draw()
        frame=Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy())
        frames.append(frame.convert('P',palette=Image.Palette.ADAPTIVE,colors=96))
    frames[0].save(out,save_all=True,append_images=frames[1:],duration=200,loop=0,optimize=True,disposal=2)
    plt.close(fig)


def distance_figure(data, out):
    from verify import read_csv
    table = read_csv(HERE / 'example-distances.csv')
    fig, axes = plt.subplots(1, 2, figsize=(11.7, 4.25), sharey=True)
    fig.subplots_adjust(left=.073, right=.982, bottom=.245, top=.716, wspace=.14)
    fig.text(.069,.914,'Distance from the extended mesh to the held-back fibre',fontsize=18,weight='bold',color=INK)
    fig.text(.07,.837,'One fixed midpoint setting. Stations at or below the dashed line count toward a continuous run.',fontsize=10.5,color='#415866')
    for ax,(case,scroll,_,_,_,scores) in zip(axes,data):
        rows=[r for r in table if r['case']==case]
        stations=[int(r['station_after_anchor_vox']) for r in rows]
        require(stations == list(range(10,51)), case)
        ax.axhspan(0,2,color='#e8f3eb')
        for arm in ('VC3D','R094','R103'):
            values=np.array([float(r[arm]) for r in rows])
            run = best = 0
            for near in values <= 2:
                run = run+1 if near else 0
                best = max(best,run)
            require(best == scores[arm], f'{case} {arm} curve')
            ax.plot(stations,values,color=COLORS[arm],lw=2.0,ls=':' if arm=='R094' else '-',label=arm)
        ax.axhline(2,color='#486359',ls='--',lw=1)
        ax.set_title(f"{scroll}    VC3D {scores['VC3D']}   ·   R094 {scores['R094']}   ·   R103 {scores['R103']}",fontsize=10.8,weight='bold',color=INK,loc='left',pad=9)
        ax.set_xlabel('Arc length after anchor (voxels)',fontsize=9)
        ax.set_xlim(10,50);ax.set_xticks([10,20,30,40,50]);ax.set_ylim(bottom=0)
        ax.spines[['right','top']].set_visible(False);ax.tick_params(labelsize=8)
    axes[0].set_ylabel('Point-to-triangle distance (voxels)',fontsize=9)
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower left',bbox_to_anchor=(.056,.038),frameon=False,ncol=3,fontsize=9)
    fig.text(.417,.074,'Each title gives the longest run out of 41 stations.',fontsize=9,color='#415866')
    fig.savefig(out,dpi=145)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path, help='New .gif for geometry or .png for CT')
    parser.add_argument('--distances', action='store_true', help='Draw example-distance curves from the paired table')
    parser.add_argument('--data-dir', type=Path, help='Official dataset root for CT')
    parser.add_argument('--download', action='store_true', help='Retrieve the two missing official CT TIFFs')
    args = parser.parse_args()
    if args.out.exists():
        parser.error('Choose a new output filename')
    data = examples()
    if args.distances:
        if args.out.suffix.lower() != '.png' or args.data_dir or args.download:
            parser.error('Use --distances --out name.png')
        distance_figure(data, args.out)
    elif args.out.suffix.lower() == '.gif' and not (args.data_dir or args.download):
        geometry_gif(data, args.out)
    elif args.out.suffix.lower() == '.png' and args.data_dir:
        crops = {}
        for case, _, block, s, _, _ in data:
            path = panel.source_file(block['ct'],args.data_dir,args.download)
            crops[case] = panel.read_crop(path, block['source_side'], s['crop_origin_zyx'])
        ct_figure(data, crops, args.out)
    else:
        parser.error('Use --out name.gif, or --data-dir PATH [--download] --out name.png')


if __name__ == '__main__':
    main()
