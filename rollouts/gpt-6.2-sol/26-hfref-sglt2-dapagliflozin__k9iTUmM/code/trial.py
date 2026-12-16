from pathlib import Path
import math,json
from statsmodels.stats.proportion import confint_proportions_2indep
D=Path('/app/data/raw');j=json.loads((D/'ct').read_text()); p=j['protocolSection']; print('trial design',p['designModule']['designInfo']); print('EF criterion',next(l for l in p['eligibilityModule']['eligibilityCriteria'].splitlines() if 'LVEF' in l));r=j['resultsSection']; o=next(o for o in r['outcomeMeasuresModule']['outcomeMeasures'] if o['type']=='PRIMARY'); print('outcome, window, arms',o['title'],o['timeFrame'],o['groups']); N=[int(x['value']) for x in o['denoms'][0]['counts']]; E=[int(x['value']) for x in o['classes'][0]['categories'][0]['measurements']];print('endpoint',N,E);p1,p0=[x/n for x,n in zip(E,N)];print('crude risks',p1,p0); print('risk difference and 95% Newcombe CI',p1-p0,confint_proportions_2indep(E[0],N[0],E[1],N[1],compare='diff',method='newcomb'));print('risk ratio and 95% log CI',p1/p0,confint_proportions_2indep(E[0],N[0],E[1],N[1],compare='ratio',method='log'))
j=json.loads((D/'renalct').read_text());print('renal study design',j['protocolSection']['designModule']['designInfo']);
for o in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
 if 'urinary' in o['title'].lower():print('renal study result',o['title'],o.get('paramType'),o.get('unitOfMeasure'),o.get('classes'),o.get('denoms'))
