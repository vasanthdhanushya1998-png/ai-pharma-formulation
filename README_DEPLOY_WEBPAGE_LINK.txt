Deploy this project as a webpage link

Files in this folder:
- app.py
- requirements.txt
- .streamlit/config.toml

Steps:
1. Create a GitHub account if you do not already have one.
2. Create a new repository, for example:
   pharma-formulation-platform
3. Upload app.py, requirements.txt, and the .streamlit folder.
4. Go to Streamlit Community Cloud:
   https://share.streamlit.io/
5. Click Create app.
6. Select your GitHub repository.
7. Main file path:
   app.py
8. Click Deploy.
9. After deployment, Streamlit gives a webpage link like:
   https://your-app-name.streamlit.app

If deployment fails:
- Open app logs in Streamlit Cloud.
- The most common problem is dependency installation, especially RDKit.
- Send the error log to ChatGPT for correction.
