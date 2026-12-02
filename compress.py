import pandas as pd
import numpy as np

df=pd.read_csv("TPM_combined_pseudobulk.csv",index_col=0)
df=df.groupby(df.index,sort=True).sum()

header=df.columns
index=df.index

parts=np.array_split(df.to_numpy(),5)

for i,part in enumerate(parts,1):
    pd.to_pickle(part,f"data_part{i}.pkl")

pd.to_pickle(header,"header.pkl")
pd.to_pickle(index,"index.pkl")



import pandas as pd
import numpy as np

parts=[pd.read_pickle(f"data_part{i}.pkl") for i in range(1,6)]

data=np.concatenate(parts,axis=0)

header=pd.read_pickle("header.pkl")
index=pd.read_pickle("index.pkl")

df=pd.DataFrame(data,columns=header,index=index)