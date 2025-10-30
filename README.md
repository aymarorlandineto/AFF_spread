# AFF_spread
The GBIF and study case data and scripts that support the findings of Amazonization
<img width="542" height="439" alt="image" src="https://github.com/user-attachments/assets/c3d439e0-853d-4677-be0a-2a553077da1c" />

https://doi.org/10.1111/faf.70032

Abstract:The spread and establishment of Amazonian species outside their native ranges through activities such as sport fishing, aquaculture, and the ornamental fish industry may lead to ecological changes in recipient ecosystems. We investigated the global distribution of Amazonian freshwater fish (AFF) and conducted a case study in the upper Paraná River Basin to assess potential impacts on fish fauna. We compiled a comprehensive dataset from multiple sources: global occurrence records from the Global Biodiversity Information Facility between 1980 and June 2024, and long-term fish fauna monitoring data collected from 1992 to 2015 across four reservoirs in the upper Paraná Basin. Global occurrences were aggregated into country-level distribution polygons to estimate species richness per nation, while records from the United States were analysed within freshwater ecoregion boundaries to highlight regions of high invasion risk. In the upper Paraná case, AFF presence was determined using a presence-absence matrix, and temporal trends in richness and proportion were analysed using linear and non-linear models. Our results, based on 76,796 records of 281 AFF species, reveal a marked increase in AFF occurrences outside the Amazon Basin, particularly in South America and the United States. In the upper Paraná River Basin, AFF richness increased until approximately 2005, while the proportion continued to rise throughout the study period. These findings support “Amazonization” as an emerging pattern with implications for native biodiversity and ecosystem functioning. This study underscores the need for targeted management strategies to mitigate the impacts of AFF introductions in freshwater environments worldwide.

Names and files:
lista_amazon.csv - list of amazonian freshwater fish species (AFF) extracted from Jézéquel et al (2020) and Chamon et al (2022)

parana_study_case.xlsx - richness and proportion of AFF sampled in four reservoirs in Upper Parana River (Brazil)

code_amazonization_parana.R - script for study case models (Upper Parana River)

tropical_realms (shapefile extensions) - shapefile of tropical biogeographic realms based on Leroy et al (2019) and Munoz-Mas et al (2023)

amazon_congo_mekong_occ.zip - contains global occurrences (for Amazon sp, Mekong sp and Congo sp) outside their native realm (filtered union from occ download GBIF https://doi.org/10.15468/dl.g46bn8, https://doi.org/10.15468/dl.d6k62t  and https://doi.org/10.15468/dl.56daff

0023879-240906103802322.zip - contains global occurrences of AFF downloaded from GBIF on Date 19 September 2024 https://doi.org/10.15468/dl.c9w9mj

amazon_basin.zip - contain amazon basin  region shapefiles

AFF_global_occ_final.zip - the final shape with global occ of AFF species outside Amazon basin 

code_amazonization_global.R - script to clean and filter the global occ of AFF species

Ref:
Jézéquel, C., Tedesco, P.A.,... Oberdorff, T. (2020). A database of freshwater fish species of the Amazon Basin. Scientific Data, 7, 96.

Chamon, C.C., Serra, J.P., Camelier, P., Zanata, A.M., Fichberg, I. & Marinho, M.M.F. (2022). Building knowledge to save species: 20 years of ichthyological studies in the Tocantins-Araguaia River basin. Biota Neotropica, 22(2), e20211296.

Muñoz‐Mas, R., Essl, F., van Kleunen, M., Seebens, H., Dawson, W., Casal, C.M.V., & García‐Berthou, E. (2023). Two centuries of spatial and temporal dynamics of freshwater fish introductions. Global Ecology and Biogeography, 32(9), 1632–1644.

Leroy, B., Dias, M.S., Giraud, E., Hugueny, B., Jézéquel, C., Leprieur, F., ... & Tedesco, P.A. (2019). Global biogeographical regions of freshwater fish species. Journal of Biogeography, 46(11), 2407–2419.

