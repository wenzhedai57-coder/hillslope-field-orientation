# Short pieces of code that made the small helper files; they use names defined in the libraries and are kept for reference


# --- French parcels with rows recorded by software ---

nb_=json.load(open('./results/notebook.ipynb')); cs=[''.join(c['source']) for c in nb_['cells'] if c['cell_type']=='code']
for key in ('country_002.npy',"V.to_pickle(CACHE/'val_france.pkl')","to_pickle(CACHE/'cal_fr_in.pkl')","(CACHE/'spec_sig.txt').write_text","open(CACHE/'spec_us.txt','w')","np.savez(CACHE/'scene_dem.npz'","np.save(CACHE/'scene_comp.npy'"):
    ii=[i for i,x in enumerate(cs) if key in x]; print(key, len(cs), ii, [re.findall(r'.{50}'+re.escape(key[-14:])+r'.{20}',cs[i])[:2] for i in ii][:8])



# --- sample of these parcels ---

nb_=json.load(open('./results/notebook.ipynb')); cs=[''.join(c['source']) for c in nb_['cells'] if c['cell_type']=='code']
for key in ('country_002.npy',"V.to_pickle(CACHE/'val_france.pkl')","to_pickle(CACHE/'cal_fr_in.pkl')","(CACHE/'spec_sig.txt').write_text","open(CACHE/'spec_us.txt','w')","np.savez(CACHE/'scene_dem.npz'","np.save(CACHE/'scene_comp.npy'"):
    ii=[i for i,x in enumerate(cs) if key in x]; print(key, len(cs), ii, [re.findall(r'.{50}'+re.escape(key[-14:])+r'.{20}',cs[i])[:2] for i in ii][:8])



# --- scene of Figure 1 ---

nb_=json.load(open('./results/notebook.ipynb')); cs=[''.join(c['source']) for c in nb_['cells'] if c['cell_type']=='code']
for key in ('country_002.npy',"V.to_pickle(CACHE/'val_france.pkl')","to_pickle(CACHE/'cal_fr_in.pkl')","(CACHE/'spec_sig.txt').write_text","open(CACHE/'spec_us.txt','w')","np.savez(CACHE/'scene_dem.npz'","np.save(CACHE/'scene_comp.npy'"):
    ii=[i for i,x in enumerate(cs) if key in x]; print(key, len(cs), ii, [re.findall(r'.{50}'+re.escape(key[-14:])+r'.{20}',cs[i])[:2] for i in ii][:8])



# --- photographs of Figure 1 ---

nb_=json.load(open('./results/notebook.ipynb')); cs=[''.join(c['source']) for c in nb_['cells'] if c['cell_type']=='code']
for key in ('country_002.npy',"V.to_pickle(CACHE/'val_france.pkl')","to_pickle(CACHE/'cal_fr_in.pkl')","(CACHE/'spec_sig.txt').write_text","open(CACHE/'spec_us.txt','w')","np.savez(CACHE/'scene_dem.npz'","np.save(CACHE/'scene_comp.npy'"):
    ii=[i for i,x in enumerate(cs) if key in x]; print(key, len(cs), ii, [re.findall(r'.{50}'+re.escape(key[-14:])+r'.{20}',cs[i])[:2] for i in ii][:8])

