### Util functions for the TIGER Study

## Developers
- Gustavo de los Campos (gdeloscampos@gmail.com)
- Alexander Grüneberg (alexander.grueneberg@googlemail.com)
- Paulino Perez (perpdgo@gmail.com)

### Illumina to raw-ped file


```R
setwd('~/Documents/TIGER_MB/Collaborations/RodneyDishman/')
#setwd('/Users/anainesvs/Dropbox/TIGER_MB/EthnicityProject/Code')
setwd('~/Dropbox/TIGER/RodneyDishman/')
aims<-read.table(file='TIGER_genotypes_P1P2_data4.txt',
       header=TRUE, sep='\t', stringsAsFactors=FALSE )

table(table(aims$snp_name))
#1469 1489 2958 
# 261   85  107 

aims$snp_name<-as.character(aims$snp_name)

(n<-length(ids<-  unique(sort(as.numeric(aims$labid))  )) )
(p<-length(snpid<-unique(aims$snp_name)))

aimsPC  <- matrix(NA, nrow=n, ncol=p)


rownames(aimsPC)<-ids
colnames(aimsPC)<-snpid

for(i in 1:p){ 
	if(i%%5==0) print(paste(round(i/p*100,0), '%',sep=''))   #i=1
    snp.j   <-snpid[i]
    aims.one<-aims[aims$snp_name==snp.j,]
    aims.one<-aims.one[order(aims.one$labid),]
    tmp<-aims.one[,grep(patter='allele', x=colnames(aims.one))]
    rownames(tmp) <- aims.one$labid
    tmp<-tmp[order(as.numeric(rownames(tmp))),]
    tmp[,1]<-ifelse(tmp[,1]=='-', NA,tmp[,1]) 
    tmp[,2]<-ifelse(tmp[,2]=='-', NA,tmp[,2]) 
    colnames(tmp)<-c(paste(snp.j, '-', 1:2, sep=''))
    
    mafA<-mafB<-character(p)
    idSnp.one<-rownames(tmp)
    (count<-table(c(tmp[,1], tmp[,2])))
     if(length(count)>1){
           fstmax <- count[1]>count[2]
           if(!fstmax) count <- count[2:1] 
           mafA[i]<-names(count[2]); mafB[i]<-names(count[1])
           tmp$x.maf<- as.numeric(tmp[,1]==mafA[i])+as.numeric(tmp[,2]==mafA[i])
           for(j in 1:nrow(tmp)){         #j=1
           		idtmp<-rownames(tmp)[j] 
           		cid<-which(rownames(aimsPC)==idtmp)
           		if(length(cid)>0) aimsPC[cid,i]<-tmp$x.maf[j]
           }
     } 
     if(length(count)==1) { 
     	   mafA[i]	<-names(count[1]); mafB[i]<- NA        
     	   rtmp <- which(rownames(aimsPC) %in% rownames(tmp))
     	   aimsPC[rtmp,i]<- 0;	
     }     
}


```

Well, now that we have read this into R, let's compute G


```R

```