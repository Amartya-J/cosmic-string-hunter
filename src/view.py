from .gallery import *
import plotly.graph_objects as go
def sky(d,a,m,w,method,step=2,catalog=True,showmask=True,highlight=None,focus=None):
    # Sample at native pixel centers, never resize the coordinate system.
    y,x=np.mgrid[0:N:step,0:N:step]
    ra,dec=w.all_pix2world(x,y,0)
    fig=go.Figure(go.Heatmap(z=stretch(a)[::step,::step],x=x[0],y=y[:,0],colorscale='gray',
        zmin=0,zmax=255,showscale=False,customdata=np.stack([ra,dec],axis=-1),
        hovertemplate='Local (%{x}, %{y})<br>RA %{customdata[0]:.7f}°<br>Dec %{customdata[1]:.7f}°<extra></extra>'))
    if showmask:
        fig.add_heatmap(z=np.where(m[::step,::step],np.nan,1),x=x[0],y=y[:,0],zmin=0,zmax=1,
            colorscale=[[0,'#e55b70'],[1,'#e55b70']],showscale=False,opacity=.6,hoverinfo='skip')
    xy=np.array(d['xy']).reshape(-1,2)
    if catalog and len(xy):
        fig.add_scatter(x=xy[:,0],y=xy[:,1],mode='markers',marker=dict(color='#7dcbe9',symbol='circle-open',size=12),name='Sources')
    p=d['paths'][method]
    path=line(p)
    if p['indices']:
        angle=np.deg2rad(p['theta'])
        n=np.array([np.cos(angle),np.sin(angle)])
        edge=p['band']/S*n
        band=np.vstack([path+edge,path[::-1]-edge])
        fig.add_scatter(x=band[:,0],y=band[:,1],fill='toself',fillcolor='rgba(255,180,70,.13)',mode='lines',line_width=0,name='Outer tolerance',hoverinfo='skip')
        fig.add_scatter(x=path[:,0],y=path[:,1],mode='lines+markers',line=dict(color='#ffbb58',dash='dash'),
            marker=dict(opacity=.01,size=9),customdata=[['path']]*len(path),name='Path '+method)
    for k in p['indices']:
        r=d['pairs'][k]
        fig.add_scatter(x=[r['x1'],r['x2']],y=[r['y1'],r['y2']],mode='lines+markers',
            line=dict(color='#64e7d9' if highlight in (k,'path') else '#f5f5fd',width=3 if highlight in (k,'path') else 1),
            marker=dict(size=12,symbol='circle-open'),customdata=[[str(k)]]*2,name=f'Pair {k}')
    center=np.array(focus if focus is not None else [255.5]*2)
    span=64 if focus is not None else N/2
    center=np.clip(center,span-.5,N-.5-span)
    x,y=center-span
    fig.add_shape(type='line',x0=x+10,x1=x+10+1/S,y0=y+2*span-12,y1=y+2*span-12,line=dict(color='white',width=3))
    fig.add_annotation(x=x+10+.5/S,y=y+2*span-21,text='1″',showarrow=False,font_color='white')
    fig.update_layout(template='plotly_dark',height=620,margin=dict(l=40,r=10,b=30,t=10),showlegend=False,
        xaxis=dict(range=[x,x+2*span],title='Window x (px)',constrain='domain',showgrid=False),
        yaxis=dict(range=[y+2*span,y],title='Window y (px)',scaleanchor='x',showgrid=False),
        clickmode='event+select',dragmode='zoom')
    return fig
def tag(path,field,method,k,label):
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('a') as f:f.write(json.dumps(dict(utc=now(),field=field,method=method,index=k,label=label))+'\n')
