argv <- commandArgs(TRUE)
countCSV <- argv[1] # "gene_count_matrix.csv"
sampleInfo <- argv[2] # "sample.info"
compInfo <- argv[3] #  "comp.info"
seprator <- argv[4] # seprator
refat1st <- argv[5] # 对照放在第二列
#
if(seprator=="true"){
	seprator=",";
}else{
	seprator="\t";
}
# 
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager",repos='https://mirrors.tuna.tsinghua.edu.cn/CRAN/')
if (!requireNamespace("DESeq2", quietly = TRUE))
    BiocManager::install("DESeq2",site_repository='https://mirrors.tuna.tsinghua.edu.cn/CRAN/')
if (!requireNamespace("apeglm", quietly = TRUE))
    BiocManager::install("apeglm",site_repository='https://mirrors.tuna.tsinghua.edu.cn/CRAN/')
library(DESeq2)
library(apeglm)
# 
counts<-read.table(countCSV,check.names=F,sep=seprator,row.names=1,header=T)
colData<-read.table(sampleInfo,header=F)
Pairindex<-read.table(compInfo,header=F)
for(i in 1:nrow(Pairindex)){
	# 获取所有对应index组合
	j<-as.vector(unlist(Pairindex[i,][1]))
	k<-as.vector(unlist(Pairindex[i,][2]))
	print(paste(j,k,sep=" vs "))
	
	sample_1 = j
	sample_2 = k
	
	# curColData<-colData[colData$condition==sample_1 | colData$condition==sample_2,]
	# curColData<-rbind(colData[colData[,3]==sample_1,],colData[colData[,3]==sample_2,])
	
	if(refat1st=='true'){
		curColData<-rbind(colData[colData[,3]==sample_1,],colData[colData[,3]==sample_2,])
	}else{
		# 孙希哲说，反过来更人性化一点
		curColData<-rbind(colData[colData[,3]==sample_2,],colData[colData[,3]==sample_1,])
	}
	
	colnames(curColData)<-c("sample","type","curCondition")
	row.names(curColData)<-curColData$sample
	### 限定比对方向 - A vs B 即 expA/expB - 20210421
	curColData$curCondition<-factor(curColData$curCondition,levels=unique(curColData$curCondition))
	# curCountData<-counts[,which(colnames(counts) %in% curColData$sample)] # 不能用=号,因为会缺失
	curCountData<-counts[,row.names(curColData)]
	curCondition<-as.vector(unlist(curColData$curCondition))
	print(curCondition)
	row.names(curCountData)<-row.names(counts)
	dds <- DESeqDataSetFromMatrix(countData = ceiling(curCountData),
		colData = curColData,
		design =~ curCondition) # factor levels were dropped which had no samples 不影响，因为没有自行去除而已
	# 过滤掉没表达或者几乎不表达的
	# 所有counts 加和 不足10 的 过滤掉
	dds <- dds[rowSums(counts(dds)) > 10,]
	dds
	# 开始做差异表达分析
	dds <- DESeq(dds)
	# res <- results(dds)
	# res <- results(dds,contrast=c("curCondition",sample_1,sample_2))
	# resOrdered <- res[order(res$padj),]
	res <- lfcShrink(dds, coef=resultsNames(dds)[2], type="apeglm")
	res
	resOrdered <- res[order(res$padj),]

	summary(resOrdered)
	# 查看有显著差异的基因的个数
	print(sum(resOrdered$padj <= 0.01 & abs(resOrdered$log2FoldChange)>=1, na.rm=TRUE))
	# 

	# 输出MAplot... 
	pdf(paste0(sample_1,"_vs_",sample_2,"_MAplot.pdf"))
	# plotMA(res, main="DESeq2", ylim=c(-2,2)) # 不同处理之间差异太大，大量超过 -2 2 这个foldchange 范围
	plotMA(res, main=paste0(sample_1,"_vs_",sample_2,("_MAplot"), ylim=c(-10,10)))
	dev.off()
	
	# 保存结果
	outDf<-as.data.frame(resOrdered)
	outDf<-(cbind(row.names(outDf),outDf))
	colnames(outDf)[1]<-"gene"
	write.table(outDf,
		file=paste0(sample_1,"_vs_",sample_2,"_results.all.xls"),quote=F,sep="\t",row.names=F)
	# 保存符合规定的结果
	write.table(outDf[(!is.na(outDf$padj)) & outDf$padj <= 0.01 & abs(outDf$log2FoldChange)>=1,],file=paste0(sample_1,"_vs_",sample_2,"_results.padj01.logFC2.xls"),quote=F,sep="\t",row.names=F)
}