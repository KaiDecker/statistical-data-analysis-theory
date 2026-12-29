# -*- coding: utf-8 -*-
"""可复现的SKU级笔记本多元统计分析。执行: python make_data.py && python analyze.py"""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
import json, math, warnings
import numpy as np, pandas as pd
from scipy.stats import chi2, kruskal, f_oneway
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import AgglomerativeClustering, KMeans
from sklearn.metrics import silhouette_score, adjusted_rand_score, calinski_harabasz_score, confusion_matrix
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.model_selection import LeaveOneOut, LeaveOneGroupOut, cross_val_predict
from sklearn.metrics import accuracy_score
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.outliers_influence import variance_inflation_factor
from scipy.stats import jarque_bera
import statsmodels.formula.api as smf
import statsmodels.api as sm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT=Path(__file__).resolve().parent
FIG=ROOT/'figures'; TAB=ROOT/'tables'; FIG.mkdir(exist_ok=True); TAB.mkdir(exist_ok=True)
D=pd.read_csv(ROOT/'launch_sku_data.csv', dtype={'article_id':str},encoding='utf-8-sig')
N=len(D)
assert N==93 and D.article_id.nunique()==40
CORE=['cpu_grade','ram_gb','ssd_gb','screen_in','refresh_hz','discrete_gpu','is_oled','battery_wh','weight_kg']
CNAME=['CPU档次','内存/GB','SSD/GB','屏幕尺寸/in','刷新率/Hz','独显/0-1','OLED/0-1','电池/Wh','重量/kg']
X=D.dropna(subset=CORE).copy().reset_index(drop=True); n=len(X); p=len(CORE)
Z=StandardScaler().fit_transform(X[CORE]); corr=np.corrcoef(Z,rowvar=False)
Ri=np.linalg.inv(corr)
partial=-Ri/np.sqrt(np.outer(np.diag(Ri),np.diag(Ri)))
np.fill_diagonal(partial,0)
rr=corr.copy();np.fill_diagonal(rr,0)
kmo=(rr**2).sum()/((rr**2).sum()+(partial**2).sum())
sign, ld=np.linalg.slogdet(corr); assert sign>0
bart=-(n-1-(2*p+5)/6)*ld
bart_df=p*(p-1)//2; bart_p=float(chi2.sf(bart,bart_df))

pca_all=PCA().fit(Z)
eigs=np.linalg.eigvalsh(corr)[::-1] # 真实相关矩阵的特征根；和sklearn偏差n/(n-1)不同
rng=np.random.default_rng(20261121)
B=500
parallel=np.zeros((B,p))
for i in range(B):
    ZZ=np.column_stack([rng.permutation(Z[:,j]) for j in range(p)])
    parallel[i]=np.linalg.eigvalsh(np.corrcoef(ZZ,rowvar=False))[::-1]
parallel95=np.quantile(parallel,.95,axis=0)

# 有理论与数字依据的三因子探索性方案，虽然平行分析95%对第三因子支持不足。
pca=PCA(n_components=3,svd_solver='full').fit(Z)
initial_loading=pca.components_.T*np.sqrt(pca.explained_variance_ratio_*p)

def varimax(Phi, gamma=1.0, q=100, tol=1e-6):
    rows,cols=Phi.shape
    R=np.eye(cols);score=0
    for i in range(q):
        old=score
        L=Phi@R
        u,s,vh=np.linalg.svd(Phi.T@(L**3-(gamma/rows)*L@np.diag(np.diag(L.T@L))))
        R=u@vh;score=s.sum()
        if old>0 and score-old<tol*old:break
    return R
R=varimax(initial_loading)
loading=initial_loading@R
score=(pca.transform(Z)/np.sqrt(pca.explained_variance_))@R
# 确保主要载荷方向为正，提高结果可解释性
for j,idx in enumerate([CORE.index('weight_kg'), CORE.index('ram_gb'), CORE.index('is_oled')]):
    if loading[idx,j]<0:
        loading[:,j]*=-1;score[:,j]*=-1
rotated_ss=(loading**2).sum(axis=0)
fac_share=rotated_ss/rotated_ss.sum()
fac_score=score@fac_share
fac_perc=(fac_score-fac_score.min())/(fac_score.max()-fac_score.min())*100
X['F1_大屏电竞']=score[:,0];X['F2_容量升级']=score[:,1];X['F3_芯片屏显']=score[:,2]
X['综合配置指数']=fac_perc
X['每千元配置指数']=fac_perc/(X.price_cny/1000)

# 二因子敏感性
pc2=PCA(n_components=2,svd_solver='full').fit(Z)
L2=pc2.components_.T*np.sqrt(pc2.explained_variance_ratio_*p)
r2=varimax(L2);F2=(pc2.transform(Z)/np.sqrt(pc2.explained_variance_))@r2
L2rot=L2@r2

rows=[];fits={}
for k in range(2,7):
    wa=AgglomerativeClustering(n_clusters=k,linkage='ward').fit_predict(score)
    centers=np.vstack([score[wa==j].mean(axis=0) for j in range(k)])
    km=KMeans(n_clusters=k,init=centers,n_init=1,random_state=2026,max_iter=400).fit(score)
    sil_w=silhouette_score(score,wa);sil_k=silhouette_score(score,km.labels_)
    ari=adjusted_rand_score(wa,km.labels_)
    rows.append({'k':k,'Ward轮廓':sil_w,'Kmeans轮廓':sil_k,'ARI':ari,'最小类样本数':int(np.bincount(km.labels_).min()),'CH指数':calinski_harabasz_score(score,km.labels_)})
    fits[k]=(wa,km)
metrics=pd.DataFrame(rows)
# 以至少8个样本为约束；k=4在可接受集合中优先轮廓最高
valid=metrics.query('最小类样本数>=8')
k=int(valid.sort_values('Kmeans轮廓',ascending=False).iloc[0].k)
assert k==4
ward,km=fits[k]
X['cluster_raw']=km.labels_
# 按价格中位数排序使簇编号稳定
order=X.groupby('cluster_raw').price_cny.median().sort_values().index.tolist()
remap={c:i+1 for i,c in enumerate(order)}
X['cluster']=X.cluster_raw.map(remap).astype(int)
name={1:'入门均衡型',2:'大内存进阶型',3:'轻薄OLED高配型',4:'电竞高刷型'}
# 由于本次价格排序的簇次序可能不同，按四类的经验特征自动起名
profiles=X.groupby('cluster')[['discrete_gpu','is_oled','ram_gb','refresh_hz']].mean()
# 每类特色依据独显占比、OLED占比、RAM和剩余来识别
labels={}
labels[int(profiles.discrete_gpu.idxmax())]='电竞高刷型'
others=[t for t in profiles.index if t not in labels]
labels[int(profiles.loc[others].is_oled.idxmax())]='轻薄OLED高配型'
others=[t for t in profiles.index if t not in labels]
labels[int(profiles.loc[others].ram_gb.idxmax())]='大内存进阶型'
others=[t for t in profiles.index if t not in labels]
labels[others[0]]='入门均衡型'
assert set(labels.values())==set(name.values())
X['类型名称']=X.cluster.map(labels)

cv_loo=cross_val_predict(LinearDiscriminantAnalysis(solver='svd'),Z,X.cluster,cv=LeaveOneOut(),n_jobs=None)
cv_grou=cross_val_predict(LinearDiscriminantAnalysis(solver='svd'),Z,X.cluster,groups=X.article_id,cv=LeaveOneGroupOut())
acc_loo=accuracy_score(X.cluster,cv_loo)
acc_grou=accuracy_score(X.cluster,cv_grou)
confusion=confusion_matrix(X.cluster,cv_loo,labels=[1,2,3,4]);cnames=[labels[i] for i in range(1,5)]

# 主回归：利用所有93条核心5连续+独显完整观测；少量品牌合并
E=D.copy();E['year']=E.year.astype(str)
E['brand_group']=E.brand.where(E.brand.isin(['联想','华硕','小米','机械革命','惠普']),'其他')
for c in ['cpu_grade','ram_gb','ssd_gb','screen_in','refresh_hz']:
    E['z_'+c]=(E[c]-E[c].mean())/E[c].std(ddof=0)
E['logprice']=np.log(E.price_cny)
base='logprice ~ z_cpu_grade + z_ram_gb + z_ssd_gb + z_screen_in + z_refresh_hz + discrete_gpu + C(year, Treatment(reference="2022"))'
formula=base+' + C(brand_group, Treatment(reference="联想"))'
res0=smf.ols(base,data=E).fit(cov_type='HC3')
res=smf.ols(formula,data=E).fit(cov_type='HC3')
rescl=smf.ols(formula,data=E).fit(cov_type='cluster',cov_kwds={'groups':E.article_id})
regdiag=smf.ols(formula,data=E).fit()
BP=het_breuschpagan(regdiag.resid,regdiag.model.exog)
JB=jarque_bera(regdiag.resid)
vifs={name:float(variance_inflation_factor(regdiag.model.exog,i)) for i,name in enumerate(regdiag.model.exog_names) if name!='Intercept'}
conf=res.conf_int(alpha=.05)
regtable=pd.DataFrame({'项':res.params.index,'系数':res.params.values,'稳健标准误HC3':res.bse.values,'p_HC3':res.pvalues.values,'p_按报道聚类':rescl.pvalues.values,'CI下限':conf[0].values,'CI上限':conf[1].values})
# 高价异常值、限时开售价稳健性
sens={}
for title,subset in [('剔除最高价款',E[E.price_cny<E.price_cny.max()]),('剔除限时首发款',E[E.article_id!='917649']),('每报道仅保留起售价一款',E.sort_values('price_cny').drop_duplicates('article_id'))]:
    model=smf.ols(formula,data=subset).fit(cov_type='HC3')
    sens[title]={'n':len(subset),'r2':model.rsquared,'adjR2':model.rsquared_adj,'gpu_coef':float(model.params.get('discrete_gpu',np.nan)),'gpu_p':float(model.pvalues.get('discrete_gpu',np.nan)),'year2023_coef':float(model.params.get('C(year, Treatment(reference="2022"))[T.2023]',np.nan)),'year2023_p':float(model.pvalues.get('C(year, Treatment(reference="2022"))[T.2023]',np.nan)),'mech_coef':float(model.params.get('C(brand_group, Treatment(reference="联想"))[T.机械革命]',np.nan))}

# 同篇报道多SKU的“组内”对照：报道固定效应消除报道/发布时间层面不变的因素。
mult=E[E.article_id.map(E.article_id.value_counts())>=2].copy()
assert len(mult)==73 and mult.article_id.nunique()==20
within_formula='logprice ~ z_cpu_grade + z_ram_gb + z_ssd_gb + discrete_gpu + C(article_id)'
within=smf.ols(within_formula,data=mult).fit(cov_type='HC3')
within_cluster=smf.ols(within_formula,data=mult).fit(cov_type='cluster',cov_kwds={'groups':mult.article_id})
withinvars=['z_cpu_grade','z_ram_gb','z_ssd_gb','discrete_gpu']
withinframe=pd.DataFrame({'变量':withinvars,'系数':[within.params[v] for v in withinvars],
                          'p_HC3':[within.pvalues[v] for v in withinvars],
                          'p_分组聚类':[within_cluster.pvalues[v] for v in withinvars]})
withinframe.to_csv(TAB/'within_report_fixed_effects.csv',index=False,encoding='utf-8-sig')
# 2因子与3因子四类分型的敏感性；三因子方案保留额外OLED特征，但在平行分析中没有达到95%阈值
ward2=AgglomerativeClustering(n_clusters=4,linkage='ward').fit_predict(F2)
centers2=np.vstack([F2[ward2==j].mean(axis=0) for j in range(4)])
km2=KMeans(n_clusters=4,init=centers2,n_init=1,random_state=2026).fit(F2)
ari_2v3=adjusted_rand_score(km.labels_,km2.labels_)

# ===================== 修订补充分析（v2） =====================
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import cohen_kappa_score

def factor_scores(Ztr, m=3, Zte=None):
    """在给定样本上重做主成分提取+Varimax，返回训练与（可选）测试样本的因子得分。"""
    pc=PCA(n_components=m,svd_solver='full').fit(Ztr)
    L0=pc.components_.T*np.sqrt(pc.explained_variance_ratio_*Ztr.shape[1])
    Rm=varimax(L0)
    f=lambda A:(pc.transform(A)/np.sqrt(pc.explained_variance_))@Rm
    return f(Ztr), (f(Zte) if Zte is not None else None)

def ward_kmeans(F,kk):
    wa=AgglomerativeClustering(n_clusters=kk,linkage='ward').fit_predict(F)
    cen=np.vstack([F[wa==j].mean(axis=0) for j in range(kk)])
    return wa, KMeans(n_clusters=kk,init=cen,n_init=1,random_state=2026,max_iter=400).fit(F)

# (1) K-means改用100次随机初始化，与Ward完全独立；并用bootstrap评价各k的稳定性
indep=[]
rng_b=np.random.default_rng(2026)
for kk in range(2,7):
    wa,kmw=fits[kk]
    kmr=KMeans(n_clusters=kk,n_init=100,random_state=2026,max_iter=400).fit(score)
    small=np.argmin(np.bincount(kmw.labels_))
    aris=[]
    for b in range(200):
        idx=rng_b.choice(n,n,replace=True)
        lb=KMeans(n_clusters=kk,n_init=20,random_state=b).fit(score[idx]).labels_
        aris.append(adjusted_rand_score(kmw.labels_[idx],lb))
    indep.append({'k':kk,'ARI_Ward_随机KMeans':adjusted_rand_score(wa,kmr.labels_),
                  'ARI_原KMeans_随机KMeans':adjusted_rand_score(kmw.labels_,kmr.labels_),
                  'bootstrap平均ARI':float(np.mean(aris)),'bootstrap_ARI_P10':float(np.quantile(aris,.1)),
                  '最小类报道数':int(X.loc[kmw.labels_==small,'article_id'].nunique()),
                  '随机KMeans轮廓':silhouette_score(score,kmr.labels_)})
indep=pd.DataFrame(indep)
metrics=metrics.merge(indep,on='k')

# (2) 判别分析：多数类基准、kappa、标准化判别系数与判别函数贡献率
majority=float(np.bincount(X.cluster).max()/n)
kappa_loo=float(cohen_kappa_score(X.cluster,cv_loo)); kappa_grou=float(cohen_kappa_score(X.cluster,cv_grou))
lda_full=LinearDiscriminantAnalysis(solver='svd').fit(Z,X.cluster)
lda_ratio=lda_full.explained_variance_ratio_
lda_scores=lda_full.transform(Z)
# 标准化判别系数 = 原系数 × 合并组内标准差
Wg=np.zeros((p,p))
for c in range(1,5):
    zc=Z[X.cluster.values==c]; Wg+=(zc-zc.mean(axis=0)).T@(zc-zc.mean(axis=0))
pooled_sd=np.sqrt(np.diag(Wg/(n-4)))
std_coef=lda_full.scalings_[:,:2]*pooled_sd[:,None]
for j in range(2):
    if std_coef[CORE.index('discrete_gpu'),j]<0 and j==0: std_coef[:,j]*=-1; lda_scores[:,j]*=-1

# (3) 嵌套的按报道留组验证：每一折在训练报道上重新标准化、提取因子、Ward+K-means聚类，
#     再训练Fisher判别；预测类别与全样本类别经匈牙利算法对齐后比较。避免测试报道参与打标签。
nested_pred=np.zeros(n,dtype=int)
art=X.article_id.values
full_lab=X.cluster.values
for a in np.unique(art):
    te=art==a; tr=~te
    sc=StandardScaler().fit(X.loc[tr,CORE]); Ztr=sc.transform(X.loc[tr,CORE]); Zte=sc.transform(X.loc[te,CORE])
    Ftr,_=factor_scores(Ztr)
    _,kmt=ward_kmeans(Ftr,4)
    # 训练折类别与全样本类别对齐
    cm=confusion_matrix(full_lab[tr],kmt.labels_+1,labels=[1,2,3,4])
    r_,c_=linear_sum_assignment(-cm); mp={c_[i]+1:r_[i]+1 for i in range(4)}
    ytr=np.array([mp[v+1] for v in kmt.labels_])
    nested_pred[te]=LinearDiscriminantAnalysis(solver='svd').fit(Ztr,ytr).predict(Zte)
nested_conf=confusion_matrix(full_lab,nested_pred,labels=[1,2,3,4]).tolist()
acc_nested=float(accuracy_score(full_lab,nested_pred)); kappa_nested=float(cohen_kappa_score(full_lab,nested_pred))

# (4) H3：年度中位价原始差异与控制后的条件差异
raw_med=D.groupby('year').price_cny.median()
h3=pd.DataFrame({'年份':[2023,2024,2025,2026]})
h3['原始中位价差']=[raw_med[y]/raw_med[2022]-1 for y in h3['年份']]
h3['仅控制配置']=[math.exp(res0.params[f'C(year, Treatment(reference="2022"))[T.{y}]'])-1 for y in h3['年份']]
h3['控制配置与品牌']=[math.exp(res.params[f'C(year, Treatment(reference="2022"))[T.{y}]'])-1 for y in h3['年份']]
h3['p_HC3']=[res.pvalues[f'C(year, Treatment(reference="2022"))[T.{y}]'] for y in h3['年份']]
h3.to_csv(TAB/'year_effects_h3.csv',index=False,encoding='utf-8-sig')

# (5) CPU档次改用虚拟变量的稳健性；各品牌样本量；1个标准差对应的原始单位
res_cpu=smf.ols(formula.replace('z_cpu_grade','C(cpu_grade)'),data=E).fit(cov_type='HC3')
cpu_dummy={t:{'coef':float(res_cpu.params[t]),'p':float(res_cpu.pvalues[t])} for t in res_cpu.params.index if 'cpu_grade' in t}
brand_n=E.brand_group.value_counts().to_dict()
sd_units={c:float(E[c].std(ddof=0)) for c in ['cpu_grade','ram_gb','ssd_gb','screen_in','refresh_hz']}

# (6) 敏感性：仅保留起售款（40条）时改用精简模型（配置+年份），避免16个参数拟合40条
lean=E.sort_values('price_cny').drop_duplicates('article_id')
lean_m=smf.ols(base,data=lean).fit(cov_type='HC3')
sens['每报道仅保留起售价一款（精简模型）']={'n':len(lean),'r2':lean_m.rsquared,'adjR2':lean_m.rsquared_adj,
   'gpu_coef':float(lean_m.params['discrete_gpu']),'gpu_p':float(lean_m.pvalues['discrete_gpu']),
   'year2023_coef':float(lean_m.params['C(year, Treatment(reference="2022"))[T.2023]']),
   'year2023_p':float(lean_m.pvalues['C(year, Treatment(reference="2022"))[T.2023]']),'mech_coef':float('nan')}

# (7) 同篇报道固定效应：20个簇偏少，补充wild cluster bootstrap（Rademacher权重、施加原假设，B=1999）
def wild_cluster_p(data,formula_full,var,groups,B=1999,seed=7):
    y,Xd=data['logprice'].values,None
    full=smf.ols(formula_full,data=data).fit(cov_type='cluster',cov_kwds={'groups':groups})
    t0=full.tvalues[var]
    restr=smf.ols(formula_full.replace(var+' + ','').replace(' + '+var,''),data=data).fit()
    fitted,u=restr.fittedvalues.values,restr.resid.values
    g_codes,g_idx=np.unique(groups,return_inverse=True)
    rngw=np.random.default_rng(seed); cnt=0
    Xmat=full.model.exog; vi=list(full.model.exog_names).index(var)
    XtXi=np.linalg.pinv(Xmat.T@Xmat); G=len(g_codes); N_,K_=Xmat.shape
    adj=G/(G-1)*(N_-1)/(N_-K_)
    for b in range(B):
        w=rngw.choice([-1.0,1.0],G)[g_idx]
        ys=fitted+w*u
        beta=XtXi@Xmat.T@ys; e=ys-Xmat@beta
        meat=np.zeros((K_,K_))
        for g in range(G):
            s=Xmat[g_idx==g].T@e[g_idx==g]; meat+=np.outer(s,s)
        V=adj*XtXi@meat@XtXi
        tb=beta[vi]/np.sqrt(V[vi,vi])
        cnt+=abs(tb)>=abs(t0)
    return float((cnt+1)/(B+1))
wild_p={v:wild_cluster_p(mult,within_formula,v,mult.article_id.values,B=1999) for v in withinvars}
withinframe['p_wild_cluster_bootstrap']=[wild_p[v] for v in withinvars]
withinframe.to_csv(TAB/'within_report_fixed_effects.csv',index=False,encoding='utf-8-sig')
metrics.to_csv(TAB/'cluster_diagnostics.csv',index=False,encoding='utf-8-sig')

# 判别结构系数：各指标与判别得分的相关系数，比标准化系数更不受共线性影响
struct=np.array([[np.corrcoef(Z[:,i],lda_scores[:,j])[0,1] for j in range(2)] for i in range(p)])
lean_gpu_share=float(lean.discrete_gpu.mean())
print('STRUCT');print(pd.DataFrame(struct,index=CNAME,columns=['LD1','LD2']).round(3).to_string())
print('lean gpu share',lean_gpu_share, 'lean gpu n', int(lean.discrete_gpu.sum()))
print(cluster_profile_tmp.round(2).to_string()) if False else None
print('INDEP',indep.round(3).to_string(index=False))
print('majority',majority,'kappa_loo',kappa_loo,'kappa_grou',kappa_grou,'nested acc',acc_nested,'kappa',kappa_nested)
print('LDA ratio',lda_ratio.round(3)); print(pd.DataFrame(std_coef,index=CNAME,columns=['LD1','LD2']).round(3).to_string())
print(h3.round(4).to_string(index=False))
print('cpu dummy',cpu_dummy); print('brand_n',brand_n); print('sd',sd_units)
print('lean',sens['每报道仅保留起售价一款（精简模型）'])
print('wild',wild_p)

# 显示数据汇总
D.groupby('year').agg(样本数=('price_cny','count'),报道数=('article_id','nunique'),价格中位数=('price_cny','median'),CPU档次中位数=('cpu_grade','median'),内存中位数=('ram_gb','median'),SSD中位数=('ssd_gb','median'),独显占比=('discrete_gpu','mean')).to_csv(TAB/'summary_by_year.csv',encoding='utf-8-sig')
D.groupby('brand').agg(样本数=('price_cny','count'),报道数=('article_id','nunique'),首发价中位数=('price_cny','median')).to_csv(TAB/'summary_by_brand.csv',encoding='utf-8-sig')
D[['price_cny']+CORE].describe().loc[['mean','std','min','50%','max']].T.to_csv(TAB/'descriptive_statistics.csv',encoding='utf-8-sig')
X['nested_pred']=nested_pred
X.to_csv(TAB/'factor_scores_and_assignments.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(loading,index=CNAME,columns=['F1','F2','F3']).to_csv(TAB/'factor_loadings.csv',encoding='utf-8-sig')
metrics.to_csv(TAB/'cluster_diagnostics.csv',index=False,encoding='utf-8-sig')
cluster_profile=X.groupby('cluster').agg(样本数=('price_cny','count'),首发价中位数=('price_cny','median'),CPU档次均值=('cpu_grade','mean'),内存均值=('ram_gb','mean'),SSD均值=('ssd_gb','mean'),屏幕英寸均值=('screen_in','mean'),刷新率均值=('refresh_hz','mean'),独显占比=('discrete_gpu','mean'),OLED占比=('is_oled','mean'),电池均值=('battery_wh','mean'),重量均值=('weight_kg','mean'))
cluster_profile.insert(0,'类别名称',[labels[z] for z in cluster_profile.index])
cluster_profile.to_csv(TAB/'cluster_profiles.csv',encoding='utf-8-sig')
pd.DataFrame(confusion,index=cnames,columns=cnames).to_csv(TAB/'lda_loo_confusion_matrix.csv',encoding='utf-8-sig')
regtable.to_csv(TAB/'price_regression_results.csv',index=False,encoding='utf-8-sig')

# LaTeX 表格工具
esc=lambda s: str(s).replace('&',r'\&').replace('%',r'\%').replace('_',r'\_').replace('#',r'\#')
def trow(row):return ' & '.join(esc(z) for z in row)+r' \\'+'\n'
def latex_table(filename,header,body,align=None):
    if align is None:align='l'+'r'*(len(header)-1)
    s=r'\begin{tabular}{'+align+'}\n'.replace('\\n','\n')
    s+=r'\toprule'+'\n'+trow(header)+r'\midrule'+'\n'
    for row in body:s+=trow(row)
    s+=r'\bottomrule'+'\n'+r'\end{tabular}'+'\n'
    (TAB/filename).write_text(s,encoding='utf-8')

annual=D.groupby('year').agg(n=('price_cny','size'),median=('price_cny','median'),ram=('ram_gb','median'),ssd=('ssd_gb','median'),gpu=('discrete_gpu','mean'))
latex_table(
    'year.tex', ['年份', 'SKU数', '中位首发价/元', '内存/GB', 'SSD/GB', '独显占比'],
    [(year, int(r.n), int(r['median']), int(r.ram), int(r.ssd), f'{r.gpu:.1%}')
     for year, r in annual.iterrows()],
    align='crrrrr',
)
latex_table(
    'loadings.tex', ['指标', 'F1 大屏电竞', 'F2 容量升级', 'F3 芯片屏显', '共同度'],
    [(CNAME[i], *(f'{v:+.3f}' for v in loading[i]), f'{np.sum(loading[i]**2):.3f}') for i in range(p)]
    + [('旋转后贡献率', *(f'{v/p:.1%}' for v in rotated_ss), f'合计{eigs[:3].sum()/p:.1%}')],
)
latex_table(
    'clusterselect.tex',
    ['类数 $k$', 'Ward轮廓', 'K-means轮廓', 'CH指数', '两法ARI',
     '随机初始ARI', 'Bootstrap ARI', '最小类SKU', '最小类报道'],
    [
        (int(r['k']), f'{r["Ward轮廓"]:.3f}', f'{r["Kmeans轮廓"]:.3f}', f'{r["CH指数"]:.1f}',
         f'{r["ARI"]:.3f}', f'{r["ARI_Ward_随机KMeans"]:.3f}', f'{r["bootstrap平均ARI"]:.3f}',
         int(r['最小类样本数']), int(r['最小类报道数'])) for _, r in metrics.iterrows()
    ],
    align='crrrrrrrr',
)
latex_table(
    'cluster.tex', ['配置类型', '样本', '中位价/元', 'CPU档次', '内存/GB', 'SSD/GB',
                    '刷新率/Hz', '重量/kg', 'OLED', '独显'],
    [(labels[i], int(r['样本数']), int(r['首发价中位数']), f'{r["CPU档次均值"]:.2f}',
      f'{r["内存均值"]:.1f}', f'{r["SSD均值"]:.0f}', f'{r["刷新率均值"]:.1f}',
      f'{r["重量均值"]:.2f}', f'{r["OLED占比"]:.1%}', f'{r["独显占比"]:.1%}')
     for i, r in cluster_profile.iterrows()],
)
latex_table(
    'lda_structure.tex', ['指标', '第一判别函数', '第二判别函数'],
    [(name, f'{ld1:+.3f}', f'{ld2:+.3f}') for name, (ld1, ld2) in zip(CNAME, struct)]
    + [('解释组间差异', f'{lda_ratio[0]:.1%}', f'{lda_ratio[1]:.1%}')],
)
latex_table(
    'lda_validation.tex', ['验证方案', '测试样本是否参与该折聚类', '正确率', r'Cohen $\kappa$'],
    [('多数类基准', '—', f'{majority:.1%}', '0.000'),
     ('SKU留一交叉验证', '是', f'{acc_loo:.1%}', f'{kappa_loo:.3f}'),
     ('按报道留组交叉验证', '是', f'{acc_grou:.1%}', f'{kappa_grou:.3f}'),
     ('嵌套按报道留组验证', '否', f'{acc_nested:.1%}', f'{kappa_nested:.3f}')],
    align='lcrr',
)

def p_value(value):
    return '$<0.001$' if value < .001 else f'{value:.3f}'

labelmapping = {
    'Intercept': '常数项', 'z_cpu_grade': 'CPU档次（标准化）', 'z_ram_gb': '内存容量（标准化）',
    'z_ssd_gb': 'SSD容量（标准化）', 'z_screen_in': '屏幕尺寸（标准化）',
    'z_refresh_hz': '刷新率（标准化）', 'discrete_gpu': '是否独显（0/1）',
}
year_terms = [term for term in regtable['项'] if 'year' in term]
brand_terms = [term for term in regtable['项'] if 'brand_group' in term]
for term in year_terms:
    labelmapping[term] = term.split('[T.')[-1].rstrip(']') + '年（对2022）'
for term in brand_terms:
    brand = term.split('[T.')[-1].rstrip(']')
    labelmapping[term] = f'{brand}（{brand_n[brand]}条，对联想）'
reg_order = ['z_cpu_grade', 'z_ram_gb', 'z_ssd_gb', 'z_screen_in', 'z_refresh_hz', 'discrete_gpu']
reg_order += year_terms + brand_terms + ['Intercept']
regbody = []
for term, r in regtable.set_index('项').loc[reg_order].iterrows():
    regbody.append((labelmapping[term], f'{r["系数"]:+.3f}', f'{r["稳健标准误HC3"]:.3f}',
                    p_value(r.p_HC3), p_value(r['p_按报道聚类'])))
latex_table('regression.tex', ['自变量', '系数', 'HC3标准误', 'HC3 $p$值', '按报道聚类 $p$值'], regbody)
latex_table(
    'year_effect.tex', ['年份', '原始中位价差', '仅控制配置', '控制配置与品牌', 'HC3 $p$值'],
    [(int(r['年份']), ('0.0%' if r['原始中位价差']==0 else f'{r["原始中位价差"]:+.1%}'),
      f'{r["仅控制配置"]:+.1%}', f'{r["控制配置与品牌"]:+.1%}', p_value(r.p_HC3))
     for _, r in h3.iterrows()],
    align='crrrr',
)
latex_table(
    'within.tex', ['解释变量', '组内系数', 'HC3 $p$值', '按报道聚类 $p$值', 'Wild bootstrap $p$值'],
    [(labelmapping[v], f'{within.params[v]:+.3f}', p_value(within.pvalues[v]),
      p_value(within_cluster.pvalues[v]),
      str(Decimal(str(wild_p[v])).quantize(Decimal('0.001'), rounding=ROUND_HALF_UP)))
     for v in withinvars],
)
sensitivity_labels = ['剔除最高价款', '剔除限时首发款', '起售款（完整设定）', '起售款（精简设定）']
latex_table(
    'sensitivity.tex', ['样本方案', '样本数', '调整 $R^2$', '独显系数', '独显 $p$值',
                        '2023年系数', '2023年 $p$值'],
    [(name, r['n'], f'{r["adjR2"]:.3f}', f'{r["gpu_coef"]:+.3f}', p_value(r['gpu_p']),
      f'{r["year2023_coef"]:+.3f}', p_value(r['year2023_p']))
     for name, r in zip(sensitivity_labels, sens.values())],
)

# 图中文字与论文正文统一：英文和数字用Times New Roman（无则用度量兼容的Liberation Serif），中文用宋体（无则用思源宋体）。
# 所有图按论文版心宽度15.5cm（6.1英寸）绘制、600dpi导出，图内不加标题（标题由论文图题给出），字号约9pt，与小五/五号正文相当。
installed_fonts = set(font_manager.get_font_names())
figure_fonts = [
    next((name for name in ('Times New Roman', 'Liberation Serif', 'TeX Gyre Termes') if name in installed_fonts), 'DejaVu Serif'),
    next((name for name in ('SimSun', 'Noto Serif CJK SC', 'FandolSong', 'Noto Serif CJK JP') if name in installed_fonts), 'sans-serif'),
]
plt.rcParams.update({'font.family':figure_fonts,'axes.unicode_minus':True,'font.size':9,'axes.labelsize':9,
                     'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8.5,'figure.dpi':150,'savefig.dpi':600,
                     'axes.spines.top':False,'axes.spines.right':False})
FW=15.5/2.54   # 版心宽度（英寸）

def save(name):
    plt.tight_layout(pad=0.4);plt.savefig(FIG/name,facecolor='white');plt.close()

# 图5.1 各年份首发价分布（箱线图+散点），补充表3.2没有的离散程度信息
fig,ax=plt.subplots(figsize=(FW,2.7))
yrs=sorted(D.year.unique()); data=[D.loc[D.year==y,'price_cny'].values for y in yrs]
ax.boxplot(data,positions=range(len(yrs)),widths=.45,showfliers=False,medianprops=dict(color='#B5472B',lw=1.4),
           boxprops=dict(color='#2F4F6F'),whiskerprops=dict(color='#2F4F6F'),capprops=dict(color='#2F4F6F'))
jit=np.random.default_rng(1)
for i,v in enumerate(data):
    ax.scatter(i+jit.uniform(-.13,.13,len(v)),v,s=9,color='#466e9d',alpha=.55,lw=0)
    ax.text(i,1500,f'n={len(v)}',ha='center',va='bottom',fontsize=8)
    ax.text(i+.27,np.median(v),f'{np.median(v):.0f}',va='center',fontsize=8,color='#B5472B')
ax.set_xticks(range(len(yrs)),[str(y) for y in yrs]);ax.set_ylim(1000,25500)
ax.set(xlabel='新品发布年份',ylabel='首发价/元')
save('launch_price_by_year.png')

# 图5.2 相关矩阵
fig,ax=plt.subplots(figsize=(FW,3.9))
im=ax.imshow(corr,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
ax.set_xticks(range(p),CNAME,rotation=30,ha='right');ax.set_yticks(range(p),CNAME)
for i in range(p):
    for j in range(p):ax.text(j,i,f'{corr[i,j]:.2f}'.replace('-','\u2212'),ha='center',va='center',fontsize=7.5,color='white' if abs(corr[i,j])>.6 else '#222222')
ax.spines[:].set_visible(False)
fig.colorbar(im,ax=ax,fraction=.035,pad=.02)
save('feature_correlation_matrix.png')

# 图5.3 特征根与平行分析
fig,ax=plt.subplots(figsize=(FW,2.6))
ax.plot(range(1,p+1),eigs,'o-',lw=1.4,ms=4,label='样本相关矩阵特征根',color='#245888')
ax.plot(range(1,p+1),parallel95,'D--',lw=1.1,ms=3.5,label='平行分析95%分位数',color='#bd7449')
ax.axhline(1,ls=':',color='#888',lw=1,label='Kaiser准则（特征根=1）')
ax.set(xticks=list(range(1,p+1)),xlabel='主成分序号',ylabel='特征根')
ax.legend(loc='upper right',frameon=False);save('factor_eigenvalues_parallel_analysis.png')

colors=['#246E9B','#C38947','#4C9474','#896BB0']
# 图5.4 聚类在前两个因子上的投影
fig,ax=plt.subplots(figsize=(FW,3.0))
for i in range(1,5):
    m=(X.cluster==i).values
    ax.scatter(score[m,0],score[m,1],s=26,alpha=.85,color=colors[i-1],label=f'{i} {labels[i]}（n={m.sum()}）',edgecolors='white',linewidths=.4)
ax.set(xlabel='F1大屏电竞因子得分',ylabel='F2容量升级因子得分')
ax.axhline(0,ls=':',lw=.6,c='#888');ax.axvline(0,ls=':',lw=.6,c='#888')
ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),frameon=False)
save('cluster_scores.png')

# 图5.5 Fisher判别得分（前两个判别函数），叉号为嵌套留组验证中判错的SKU
fig,ax=plt.subplots(figsize=(FW,3.0))
wrong=nested_pred!=full_lab
for i in range(1,5):
    m=(X.cluster==i).values
    ax.scatter(lda_scores[m&~wrong,0],lda_scores[m&~wrong,1],s=26,alpha=.85,color=colors[i-1],label=f'{i} {labels[i]}',edgecolors='white',linewidths=.4)
    ax.scatter(lda_scores[m&wrong,0],lda_scores[m&wrong,1],s=34,marker='x',color=colors[i-1],linewidths=1.2)
ax.scatter([],[],marker='x',color='#555',label='嵌套留组验证判错')
ax.set(xlabel=f'第一判别函数得分（{lda_ratio[0]*100:.1f}%）',ylabel=f'第二判别函数得分（{lda_ratio[1]*100:.1f}%）')
ax.axhline(0,ls=':',lw=.6,c='#888');ax.axvline(0,ls=':',lw=.6,c='#888')
ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),frameon=False)
save('discriminant_scores.png')

# 图5.6 回归系数及95% HC3置信区间
fig,ax=plt.subplots(figsize=(FW,2.7))
regsel=regtable[regtable['项'].isin(['z_cpu_grade','z_ram_gb','z_ssd_gb','z_screen_in','z_refresh_hz','discrete_gpu'])].copy()
regsel['order']=regsel['项'].map({z:i for i,z in enumerate(['z_cpu_grade','z_ram_gb','z_ssd_gb','z_screen_in','z_refresh_hz','discrete_gpu'])})
regsel=regsel.sort_values('order')
y=np.arange(len(regsel))
ax.errorbar(regsel['系数'],y,xerr=[regsel['系数']-regsel['CI下限'],regsel['CI上限']-regsel['系数']],fmt='o',ms=4,capsize=3,color='#32698D',lw=1.2)
ax.axvline(0,c='#999',ls=':');ax.set(yticks=y,yticklabels=[labelmapping[z] for z in regsel['项']],xlabel='对数首发价模型系数及95% HC3置信区间')
ax.invert_yaxis();save('price_regression_coefficients.png')

# 自动论文宏，避免手工复制与代码输出不一致
q=lambda z: f'{z:.3f}'
stats={
 'n_within':len(mult),'n_within_articles':int(mult.article_id.nunique()),'within_r2adj':float(within.rsquared_adj),'within':{v:{'coef':float(within.params[v]),'p_hc3':float(within.pvalues[v]),'p_article':float(within_cluster.pvalues[v])} for v in withinvars},'ari_2v3_factors':float(ari_2v3),
 'n_all':N,'n_articles':int(D.article_id.nunique()),'n_factor':n,'n_factor_articles':int(X.article_id.nunique()),
 'kmo':float(kmo),'bartlett_chi2':float(bart),'bartlett_df':bart_df,'bartlett_p':bart_p,
 'eigenvalues':eigs.tolist(),'parallel95':parallel95.tolist(),'explained_variance3':float(eigs[:3].sum()/p),
 'rotated_shares':(rotated_ss/p).tolist(),'cluster_choice':k,'sil_ward':float(silhouette_score(score,ward)),
 'sil_kmeans':float(silhouette_score(score,km.labels_)),'ari_ward_kmeans':float(adjusted_rand_score(ward,km.labels_)),
 'acc_loo':float(acc_loo),'acc_leave_article_out':float(acc_grou),'cluster_names':{str(k):v for k,v in labels.items()},
 'r2':float(res.rsquared),'r2adj':float(res.rsquared_adj),'r2_config_year':float(res0.rsquared),'r2adj_config_year':float(res0.rsquared_adj),
 'bp_p':float(BP[1]),'jb_p':float(JB.pvalue),'max_vif':max(vifs.values()),'vif':vifs,
 'regression':{r['项']:{x:float(r[x]) for x in ['系数','稳健标准误HC3','p_HC3','p_按报道聚类','CI下限','CI上限']} for _,r in regtable.iterrows()},
 'sensitivity':sens,'price_median':float(D.price_cny.median()),'price_min':float(D.price_cny.min()),'price_max':float(D.price_cny.max()),
 'year_counts':{str(k):int(v) for k,v in D.year.value_counts().sort_index().items()},'brand_counts':{str(k):int(v) for k,v in D.brand.value_counts().items()},
 'missing':{k:int(v) for k,v in D[CORE].isna().sum().items()},'lda_confusion':confusion.tolist(),
 'parallel_three':int((eigs[:3]>parallel95[:3]).sum()),'cluster_profile':cluster_profile.reset_index().to_dict(orient='records'),
 'regtable':regtable.to_dict(orient='records'),
 'cluster_indep':indep.to_dict(orient='records'),'majority':majority,'kappa_loo':kappa_loo,'kappa_grou':kappa_grou,
 'loadings2':L2rot.tolist(),'acc_nested':acc_nested,'nested_confusion':nested_conf,'kappa_nested':kappa_nested,'lda_ratio':lda_ratio.tolist(),'lda_structure':struct.tolist(),
 'h3':h3.to_dict(orient='records'),'cpu_dummy':cpu_dummy,'brand_n':brand_n,'sd_units':sd_units,'wild_p':wild_p,'lean_gpu_n':int(lean.discrete_gpu.sum())
}
(ROOT/'results.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2,default=str),encoding='utf-8')

# 40 个来源URL的简明附表
links=D[['article_id','year','brand','source_url']].drop_duplicates('article_id').sort_values(['year','article_id'])
links.to_csv(TAB/'source_links.csv',index=False,encoding='utf-8-sig')
with (TAB/'urls.tex').open('w',encoding='utf-8') as f:
 f.write(r'\begin{longtable}{cccl}'+'\n'+r'\caption{公开报道来源索引（全部40篇，原始SKU明细另见CSV）}\label{tab:urls}\\'+'\n'+r'\toprule'+'\n'+r'年份 & 品牌 & 报道编号 & 首发报道链接 \\'+'\n'+r'\midrule'+'\n'+r'\endfirsthead'+'\n'+r'\toprule'+'\n'+r'年份 & 品牌 & 报道编号 & 首发报道链接 \\'+'\n'+r'\midrule'+'\n'+r'\endhead'+'\n')
 for _,r in links.iterrows():
  f.write(f'{int(r.year)} & {r.brand} & {r.article_id} & '+r'\url{'+r.source_url+'}'+r' \\'+'\n')
 f.write(r'\bottomrule'+'\n'+r'\end{longtable}'+'\n')

print('n_all',N,'n_articles',len(links),'n_factor',n,'factor_articles',X.article_id.nunique())
print('KMO',kmo,'Bartlett',bart,bart_p,'eig',eigs[:4],'parallel95',parallel95[:4])
print('rotated factors',rotated_ss/p,'clusters',labels)
print('Kselection',metrics.round(3).to_string(index=False))
print('LOO',acc_loo,'LeaveArticleOut',acc_grou)
print('mainreg R2',res.rsquared,'adj',res.rsquared_adj,'BP',BP[1], 'JB',JB.pvalue,'maxVIF',max(vifs.values()))
print(regtable[['项','系数','p_HC3','p_按报道聚类']].round(4).to_string(index=False))
print('sensitivity',json.dumps(sens,ensure_ascii=False,indent=2))
