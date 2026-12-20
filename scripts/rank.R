# Codex | 2026-12-20 08:44 Montréal | Two-stage robust rank aggregation from worksheet rows
# Codex | 2026-12-20 08:55 Montréal | Additional tie-order diagnostic
# Codex | 2026-12-20 09:04 Montréal | Remove each patient from both arms in turn
stopifnot(packageVersion("RobustRankAggreg")=="1.2.1")
directory <- Sys.getenv("OUTPUT_DIR")
tab <- read.csv(file.path(directory,"lists.csv"),na.strings="",stringsAsFactors=FALSE)
stopifnot(!anyNA(tab),nrow(tab)==4932,all(tab$response %in% c("Sensitive","Resistant")))
aggregate_rank <- function(x) {
    y <- RobustRankAggreg::aggregateRanks(glist=unname(x),method="RRA",full=FALSE,exact=FALSE)
    stopifnot(setequal(y$Name,unique(unlist(x))),!anyDuplicated(y$Name),all(is.finite(y$Score)))
    y
}
arm <- function(x,alphabetical) {
    ids <- unique(x$patient)
    stopifnot(length(ids)>=2)
    combined <- lapply(ids,function(id) {
        g <- x[x$patient==id,]
        lists <- lapply(unique(g$row),function(key) {
            row <- g[g$row==key,]
            stopifnot(identical(row$position,seq_len(nrow(row))),!anyDuplicated(row$name))
            row$name
        })
        if(length(lists)==1L)return(lists[[1]])
        z <- aggregate_rank(lists)
        if (alphabetical) z$Name[order(z$Score,z$Name,method="radix")] else z$Name[order(z$Score)]
    })
    result <- aggregate_rank(combined)
    result$rank <- rank(result$Score,ties.method="average")
    result
}
calculate <- function(x,alphabetical=FALSE) {
    first <- arm(x[x$response=="Sensitive",],alphabetical)
    second <- arm(x[x$response=="Resistant",],alphabetical)
    labels <- union(first$Name,second$Name)
    align <- function(a){
        i <- match(labels,a$Name)
        data.frame(score=ifelse(is.na(i),1.5,a$Score[i]),rank=ifelse(is.na(i),nrow(a)+1,a$rank[i]))
    }
    s <- align(first)
    r <- align(second)
    result <- data.frame(Name=labels,Score_sens=s$score,Rank_sens=s$rank,Score_res=r$score,Rank_res=r$rank,
                         Delta=s$rank-r$rank,selected=s$score>=.05 & r$score<.05 & r$rank<s$rank)
    result <- result[order(-result$Delta),]
    stopifnot(!anyNA(result),!anyDuplicated(result$Name))
    result
}
for(group in c("Positive","Low")){
    x <- tab[tab$group==group,]
    save_result <- function(tbl,kind) write.csv(tbl,file.path(directory,paste0(group,"_",kind,".csv")),row.names=FALSE)
    primary <- calculate(x)
    save_result(primary,"ranks")
    save_result(calculate(x,TRUE),"alphabetical")
    ids <- unique(x$patient)
    stopifnot(length(ids)==if(group=="Positive") 8L else 5L)
    keep <- vapply(ids,function(id){
        reduced <- x[x$patient!=id,]
        stopifnot(nrow(reduced)<nrow(x),!id %in% reduced$patient)
        fit <- calculate(reduced)
        stopifnot(all(fit$Name %in% primary$Name))
        primary$Name %in% fit$Name[fit$selected]
    },logical(nrow(primary)))
    stopifnot(ncol(keep)==length(ids),!anyNA(keep))
    save_result(data.frame(omission=seq_along(ids),selected=unname(colSums(keep)),
                           retained=unname(colSums(keep[primary$selected,,drop=FALSE]))),"omissions")
    save_result(data.frame(Name=primary$Name,primary=primary$selected,qualifies=rowSums(keep),
                           omissions=length(ids)),"stability")
}
cat("PASS ranks\n")
