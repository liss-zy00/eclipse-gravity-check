"""Step 0. Download the gravity series: Wei Luan, 2024, https://doi.org/10.5281/zenodo.14545565 (CC BY 4.0), 29 MB."""
import os,urllib.request,zipfile
os.makedirs('data/sg',exist_ok=True); z='data/sg.zip'
if not os.path.exists(z):
    urllib.request.urlretrieve('https://zenodo.org/api/records/14545565/files/Global%20superconducting%20gravimeter%20observation%20residual%20dataset.zip/content',z)
for i in zipfile.ZipFile(z).infolist():
    n=os.path.basename(i.filename)
    if n.endswith(('.ggp','.txt')): open('data/sg/'+n,'wb').write(zipfile.ZipFile(z).read(i))
print(len(os.listdir('data/sg')),'files')
