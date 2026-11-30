# GitHub setup

The current workspace contains the prepared repository content. Git and the GitHub CLI are not installed in the current environment, so the final remote creation and push must be done from a computer with Git installed or through the GitHub web interface.

Recommended repository name:

`landsat-ecostress-thermal-indicators`

Recommended public repository description:

`Reproducible workflow for urban thermal indicators from Landsat and ECOSTRESS.`

From PowerShell after installing Git, run the following in this package directory:

```powershell
git init
git add .
git commit -m "Prepare RSASE thermal indicator workflow v1.0.0"
git branch -M main
git remote add origin https://github.com/YOUR-ACCOUNT/landsat-ecostress-thermal-indicators.git
git push -u origin main
```

The `.gitignore` excludes raw satellite archives, restricted local data and large generated outputs. Before `git add`, inspect the staged files with `git status` and confirm that no credentials, local paths or restricted source data are present.

Then create a GitHub release named `v1.0.0`. Connect the repository in Zenodo and enable release archiving. The Zenodo record should describe the included data, omitted source archives and the exact reproduction commands.
