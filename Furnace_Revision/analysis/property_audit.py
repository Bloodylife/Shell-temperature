from extended import *
data=pd.read_csv(project/'retrained/reference_data.csv')
rows=[]
for g in ('JM23','JM26'):
    y=direct((g,'board','micro'),np.array([[98,50,50]]))[0]
    for mat,cold,hot in [(g,y[2]+y[0]/500,1200),('board',y[3]+y[0]/500,y[2]),('micro',y[1]+y[0]*(1/500+.0015/45),y[3])]:
        t,k=CURVES[mat]
        rows.append(dict(wall=g,material=mat,cold_C=cold,hot_C=hot,k_first_tabulated_C=min(t),k_last_tabulated_C=max(t),clamp_low_C=max(0,min(t)-cold),clamp_high_C=max(0,hot-max(t))))
save('property_coverage',rows)
rows=[]
for grade,x,k in [('JM23',[400,600,800,1000],[.12,.14,.17,.19]),('JM26',[400,600,800,1000,1200],[.25,.27,.30,.33,.35])]:
    for variant in ['register','alternate_catalogue']:
        if variant=='alternate_catalogue': CURVES[grade]=(x,k)
        y=direct((grade,'board','micro'),np.array([[98,50,50]]))[0]
        rows.append(dict(brick=grade,curve=variant,flux_W_m2=y[0],shell_C=y[1],board_C=y[2],panel_C=y[3]))
save('source_curve_check',rows)
