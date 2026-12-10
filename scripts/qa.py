import pandas as pd, itertools
d1=pd.read_csv('01_raw/D1_trends_allyears.csv'); d2=pd.read_csv('01_raw/D2_agespecific_counts.csv'); d4=pd.read_csv('01_raw/D4_allcountries_ASR.csv')
print('D1 combos measure x metric x age:'); print(d1.groupby(['measure_name','metric_name','age_name']).size())
# Q1 years
g=d1.groupby(['measure_name','metric_name','cause_name','location_name','age_name','sex_name']).year.nunique()
print('Q1 D1 combos with !=32 yrs:', (g!=32).sum())
# missing combos
print('D1 cause x measure counts:'); print(d1.groupby(['cause_name','measure_name']).size().unstack())
# Q3 sex sum (Number, All ages)
n=d1[(d1.metric_name=='Number')&(d1.age_name=='All ages')]
p=n.pivot_table(index=['measure_name','cause_name','location_name','year'],columns='sex_name',values='val')
rel=((p.Male+p.Female)/p.Both-1).abs()
print('Q3 max rel diff M+F vs Both:', rel.max())
# Q4 age sum D2 vs D1 All ages
a=d2.groupby(['measure_name','cause_name','location_name','year']).val.sum()
b=n[n.sex_name=='Both'].set_index(['measure_name','cause_name','location_name','year']).val
j=pd.concat([a.rename('agesum'),b.rename('allages')],axis=1,join='inner')
print('Q4 rows', len(j), 'max rel diff', ((j.agesum/j.allages-1).abs()).max())
# Q5 causes sum vs Oral disorders (Number, Both, All ages, prevalence & YLD)
s=n[(n.sex_name=='Both')]
pc=s.pivot_table(index=['measure_name','location_name','year'],columns='cause_name',values='val')
kids=['Caries of deciduous teeth','Caries of permanent teeth','Edentulism','Other oral disorders','Periodontal diseases']
r=pc[kids].sum(axis=1)/pc['Oral disorders']
print('Q5 sum(children)/parent by measure:'); print(r.groupby(level=0).agg(['min','max']))
# Q7 missing/zero
for name,d in [('D1',d1),('D2',d2),('D4',d4)]:
    print(name,'NaN val',d.val.isna().sum(),'zeros',(d.val==0).sum(),'neg',(d.val<0).sum(),'lower>val',(d.lower>d.val).sum(),'upper<val',(d.upper<d.val).sum())
print('D4 locations', d4.location_id.nunique())
