from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import streamlit as st
from src.view import *
from lensing import splitting_arcsec

st.set_page_config(page_title='String Hunter',layout='wide')
st.title('Cosmic String Hunter')
rid=json.loads((RES/'lock.json').read_text())['id']
choices=sorted(p.name for p in OUT.glob('seed-*') if (p/'field.json').exists())
if (tile.exists() and (OUT/'mask.fits').exists()) or (OUT/'observed/field.json').exists():choices+=['observed']
if not choices:
    st.info('Run python -m src demo to generate a simulated field.')
    st.stop()
name=st.sidebar.selectbox('Review field',choices)
d,a,m,w=get_field(name)
method=st.sidebar.radio('Path ranking',['B','A'],format_func=lambda k:'B · Similarity' if k=='B' else 'A · Geometry')
p=d['paths'][method]
st.sidebar.info(f"{d['kind']} · {name}  \nOrigin ({d['x']}, {d['y']})  \n{rid}")
st.caption(f"{d['kind']}  /  {name}  /  {m.sum()*S**2/3600:.6f} arcmin² usable  /  0.03″ per pixel")
view,ev,exp,physics=st.tabs(['Sky map','Evidence','Experiment','Physics · SIMULATED'])
key=f'{name}-{method}'
with view:
    left,right=st.columns([3,1])
    with right:
        st.metric('Path score',f"{p['score']:.3f}")
        st.metric('Drop without strongest',f"{p['drop']:.3f}")
        st.caption(f"{len(p['indices'])} distinct pairs · Weight is not a probability.")
        native=st.toggle("Native FITS pixels", key="native-"+key)
        cat=st.toggle('Show sources',True)
        mask=st.toggle('Show mask',True)
        st.caption('Select the gold path or a pair endpoint. Pan and zoom with the toolbar. Red pixels are excluded. The band shows the largest pair tolerance.')
        st.download_button('Source window FITS',data=(lambda f:(fits.writeto(f,a,w.to_header()),f.getvalue())[1])(io.BytesIO()),file_name=f"{d['kind']}_{name}.fits")
    with left:
        state=st.session_state.get('selection-'+key,'path')
        focus=st.session_state.get('focus-'+key) if native else None
        fig=sky(d,a,m,w,method,1 if native else 2,cat,mask,state,focus)
        event=st.plotly_chart(fig,key='sky-'+key,on_select='rerun',selection_mode='points',config={'scrollZoom':True})
        points=event.selection.points
        if points:
            value=points[-1].get('customdata',[])
            if isinstance(value,list) and len(value)==1:
                val='path' if value[0]=='path' else int(value[0])
                if val!=state:
                    st.session_state['selection-'+key]=val
                    st.rerun()
        st.caption(f"Highlighted evidence · {p['indices'] if state=='path' else state}")
with ev:
    if p['indices']:
        options=p['indices']
        k=st.selectbox('Supporting pair',options,index=options.index(state) if state in options else 0,key=f'pair-{key}-{state}')
        r=d['pairs'][k]
        st.write(f"Separation {r['sep']:.3f}″ · Flags "+(', '.join(s for s in ['partial','unresolved','invalid'] if r.get(s)) or 'none'))
        if not r['invalid']:
            u,v,res,s=evidence(d,a,m,k)
            imgs=list(thumbs(u,v,res,s))
            for col,im,title in zip(st.columns(3),imgs,['Source 1','Source 2','Signed residual · red positive']):
                col.image(im.resize((252,252),Image.Resampling.NEAREST),caption=title)
            blink=st.radio('Toggle matched cutouts',[1,2],horizontal=True)
            st.image(imgs[blink-1].resize((231,231),Image.Resampling.NEAREST))
            st.caption(f"Flux ratio {r['ratio']:.3f} · Size difference {r['size_diff_px']:.2f} px · Orientation difference {r['angle_diff_deg']:.1f}° · Correlation {r['corr']:.3f} · RMS {r['residual_sigma']:.2f} σ")
        def focus_on(x,y):
            st.session_state['focus-'+key]=[x,y]
            st.session_state['native-'+key]=True
        for j,col in zip([1,2],st.columns(2)):
            x,y=r['x'+str(j)],r['y'+str(j)]
            ra,dec=w.all_pix2world(x,y,0)
            if col.button(f"Focus {j} · ({x+d['x']:.2f}, {y+d['y']:.2f}) px",on_click=focus_on,args=(x,y)):
                st.toast('Sky map centered on source.')
            col.caption(f'{ra:.7f}°, {dec:.7f}°')
        label=st.selectbox('Review tag',['blend','artifact','ordinary lens','unresolved','requires follow-up'])
        if st.button('Save review'):
            tag(ROOT/'reviews'/f'{rid}.jsonl',name,method,k,label)
            st.success('Saved separately from scores.')
    else:st.info('No supporting pair.')
with exp:
    report=json.loads((RES/'metrics.json').read_text())
    st.subheader('SIMULATED · Resolved injections')
    st.warning('The nominal 5% rule flagged 1/80 untouched fields for A and 6/80 for B. A needed 19 supports for a six-pair injection. Equal-rate superiority is unproven.')
    level=st.select_slider('Integrated model flux in pixel σ',C['levels'],value=300)
    cells=[c for c in report['cells'] if c['level']==level]
    f=go.Figure()
    for k,color in zip('AB',['#499cbf','#df803b']):
        rr=[c['resolved'] for c in cells]
        rates=np.array([z[k+'_rate'] for z in rr])
        lo,hi=np.array([z[k+'_ci'] for z in rr]).T
        f.add_scatter(x=C['splittings'],y=rates,name=k,line_color=color,error_y=dict(type='data',symmetric=False,array=hi-rates,arrayminus=rates-lo),customdata=[z['n'] for z in rr],hovertemplate='%{y:.1%} · n=%{customdata}')
    f.update_layout(xaxis_title='Splitting (arcsec)',yaxis_title='Recovery · 95% Wilson interval',yaxis_tickformat='.0%')
    st.plotly_chart(f)
    st.caption(f"Resolved denominators {[z['n'] for z in rr]} · 50 injections per cell · 750 total · 279 windows · {report['test_area_arcmin2']:.6f} arcmin²")
    c=pd.read_csv(RES/'controls.csv')
    h=go.Figure()
    for title,g in c.groupby('kind'):
        h.add_histogram(x=g[method],histnorm='probability',name=f'{title} · {len(g)}',opacity=.6)
    h.add_vline(x=p['score'],annotation_text='Selected',line_dash='dash')
    h.update_layout(xaxis_title='Maximum score · '+method,yaxis_title='Fraction of fields',barmode='overlay')
    st.plotly_chart(h)
    st.caption('999 resamples of 205 blocks and 80 untouched windows. Catalog examples and the toy demo use different inputs. Their markers are illustrative only.')
with physics:
    st.subheader('SIMULATED · Ideal straight string')
    tension=10**st.slider('log₁₀ dimensionless tension',-10.,-5.,-7.)
    inc=st.slider('Inclination (degrees)',0,90,90)
    ratio=st.slider('Assumed distance ratio D_ls / D_s',0.,1.,.5)
    split=splitting_arcsec(tension,ratio,inc)
    st.metric('Predicted separation',f'{split:.4f}″ · {split/S:.2f} px')
    f=go.Figure()
    for sign in [-1,1]:
        f.add_scatter3d(x=[0,1-ratio,1],y=[0,sign*split/2,0],z=[0,0,0],mode='lines+markers',text=['Observer','Image ray','Source'])
    f.add_scatter3d(x=[1-ratio]*2,y=[0,0],z=[-1,1],mode='lines',name='String')
    f.update_layout(showlegend=False,scene=dict(xaxis_title='Assumed depth',yaxis_title='Angle (″)',zaxis_title='String axis'))
    st.plotly_chart(f)
    st.caption('Schematic only. Assumed unit source depth and exaggerated ray offsets. No distance inferred from the field.')
