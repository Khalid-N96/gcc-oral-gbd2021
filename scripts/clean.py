import pandas as pd
keep=['measure_name','location_id','location_name','sex_name','age_id','age_name','cause_id','cause_name','metric_name','year','val','upper','lower']
ren={'measure_name':'measure','location_name':'location','sex_name':'sex','age_name':'age','cause_name':'cause','metric_name':'metric'}
short={'DALYs (Disability-Adjusted Life Years)':'DALYs','YLDs (Years Lived with Disability)':'YLDs'}
for f in ['D1_trends_allyears','D2_agespecific_counts','D4_allcountries_ASR']:
    d=pd.read_csv(f'01_raw/{f}.csv')[keep].rename(columns=ren)
    d['measure']=d.measure.replace(short)
    d=d.sort_values(['measure','metric','cause','location','sex','age','year'])
    d.to_csv(f'02_clean/{f}_clean.csv',index=False)
    print(f, d.shape)
# D3 population (no cause columns)
keep3=[k for k in keep if k not in ('cause_id','cause_name')]
d=pd.read_csv('01_raw/D3_population.csv')[keep3].rename(columns=ren)
d.to_csv('02_clean/D3_population_clean.csv',index=False)
print('D3_population', d.shape)
d1=pd.read_csv('02_clean/D1_trends_allyears_clean.csv')
q=d1[(d1.measure=='Prevalence')&(d1.metric=='Rate')&(d1.age=='Age-standardized')&(d1.sex=='Both')&(d1.cause=='Oral disorders')]
t=q.pivot_table(index='location',columns='year',values='val')[[1990,2019,2021]]
t['chg_1990_2021_%']=(t[2021]/t[1990]-1)*100
print(t.round(1).sort_values(2021,ascending=False))
