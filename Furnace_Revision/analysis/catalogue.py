from extended import *
def run():
    rows=[]
    for g in cases('B'):
        mm=grid_points('B')
        for batch in np.array_split(mm,8):
            y=direct(g,batch);shell=y[:,1]<=80;board=y[:,2]>1000
            p=acceptable(g,y,limits);_catalog=(batch[:,-1]<=40) if g[-1]=='micro1200' else np.ones(len(batch),bool)
            rows.append(dict(stack='B',grades='/'.join(g),shell_pass_board_over=int((shell&board).sum()),within_panel_range=int(_catalog.sum()),pass_within_panel_range=int((p&_catalog).sum())))
    for g in cases('D'):
        mm=grid_points('D');y=direct(g,mm);p=acceptable(g,y,limits);ok=(mm[:,-1]<=40) if g[-1]=='micro1200' else np.ones(len(mm),bool)
        rows.append(dict(stack='D',grades='/'.join(g),shell_pass_board_over=0,within_panel_range=int(ok.sum()),pass_within_panel_range=int((p&ok).sum())))
    pd.DataFrame(rows).groupby(['stack','grades']).sum().reset_index().to_csv(OUT/'catalogue_filter.csv',index=False)
    rows=[]
    for g in ['JM23','JM26']:
        dims=np.array(list(itertools.product([64,76,114],[25,50],[25,40,50])))
        dims=dims[(dims.sum(axis=1)+1.5)<=200]
        y=direct((g,'board','micro'),dims);p=acceptable((g,'board','micro'),y,limits)
        for v,a,b in zip(dims,y,p): rows.append(dict(grade=g,brick_mm=v[0],board_mm=v[1],panel_mm=v[2],flux_W_m2=a[0],shell_C=a[1],board_C=a[2],panel_C=a[3],thermal_pass=b))
    save('catalogue_candidates',rows)
if __name__=='__main__':run()
