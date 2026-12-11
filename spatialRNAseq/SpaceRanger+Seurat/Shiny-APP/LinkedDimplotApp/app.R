# credentials <- readRDS("/srv/shiny-server/DataHub/initiated.account.and.password.rds")
# credentials <- Reduce(rbind, credentials)
# credentials <- credentials[!duplicated(credentials),]
# rownames(credentials) <- NULL
# saveRDS(credentials,file = "/srv/shiny-server/DataHub/App-passwords.rds")

library(SeuratExplorerServer)
launchSeuratExplorerServer(Encrypted = TRUE,
                           credentials = readRDS("/srv/shiny-server/DataHub/data/App-passwords.rds"),
                           paramterfile = "data_meta.rds",
                           TechnicianEmail = "zhangyongchao@nibs.ac.cn",
                           TechnicianName = "ZhangYongchao",
                           verbose = FALSE)
