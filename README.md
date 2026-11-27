# Survival Analysis of patients with cirrhosis from the CSL1 Trial

Between 1962 and 1969, several patients suffering from cirrhosis joined CSL1, a randomized clinical trial conducted by the Copenhagen Study Group for Liver Diseases. The aim was to evaluate the effect of treatment with a drug, prednisone. In total, 488 patients were treated with either prednisone or placebo. The patients were followed until September 1974. It is known that some died before that date, so their survival time from the randomization date is known exactly. Others withdrew from the trial before September 1974 or were still alive by then, so their survival time is right-censored.

In the dataset that we will analyze, the following information is given for each patient:

- *Id*: Patient number

- *Death*: Indicator of right-censoring (0) or known death (1)

- *Time*: Days since randomization

- *Treatment*: Administration of Prednisone or Placebo

- *Sex*: Female or Male

- *Ascites*: Initial amount of fluid in the abdominal cavity: None, Little or Moderate

- *Age*: Years old at the beginning

- *Prothrombin*: Initial index of blood clotting capacity, measured as percentage of normal blood clotting

First, we will perform a brief exploratory data analysis. Then, we will perform a statistical analysis using survival analysis techniques. We will fit Parametric models, Non-Parametric models and Semi-Parametric models.

For visualization on GitHub, click the .md file, which is rendered directly. If you want to run the code, download the .Rmd notebook containing the R code chunks. The notebook is also provided in the .html document format.
