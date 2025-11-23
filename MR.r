数据库需要自己找，可以去gwas catlog找，也可以自己找文章去下载，推荐是自己找文章下载，
这样数据比较全，也保真，
用ieu也行，这个比较方便，代码也更简单，更推荐自己找GWAS文章，本地数据会了，ieu的一样用
这部分就去网上看看教程吧，统计方法不重要，最重要的是选题


#先安包
install.packages("openxlsx")
install.packages("devtools")
library(devtools)
devtools::install_github("MRCIEU/TwoSampleMR")#一般不用更新，选3就行，要开魔法网络
options(download.file.method = "wininet") #如果下载不了跑这行代码，再下载，不过是一次性的，重新开R要重新搞,不过一次性也就够了，跑完安装好就行了


#cmr-银屑病

.libPaths()
.libPaths("D:/SoftR-4.4.1/library")


#读取必要的包
rm(list = ls())
library(TwoSampleMR)
library(openxlsx)

#设定工作路径，这里我放在E盘CMR文件夹里了，或者Session——Set Working Diretory——choose Diretory
setwd("D:/MR/cmr")

#定义a数据集，SNP多读取有点慢
a<-read.table("ukb_phase1to3_heart_may_2022_pheno82.fastGWA",header= T)

#看一下a数据
#View(a)

#相关性设置：看到好多数据，要把P小于5e-8的挑出来搞到b数据集里面（我这里列名是P，你可能不是）
b<-subset(a,P<5e-6)


#可以看一下b数据
#View(b)

#把b数据写到csv表格里面去,会生成在工作路径里,可以去改一下列名，想改改，不改也行
file_name <- "exposure_82.csv"
write.csv(b, file = file_name)

# 将文件移动到TwoSampleMR的根目录下
file.copy(file_name, paste0("C:/Users/Admin/AppData/Local/R/win-library/4.4/TwoSampleMR/CMRdata/", file_name),overwrite = TRUE)

#先定义cmr_exp_dat
cmr<- system.file("CMRdata", file_name, package = "TwoSampleMR")

#如果重新偷懒跑就跑下面这行，否则忽略
cmr<- system.file("CMRdata", "exposure_82.csv", package = "TwoSampleMR")

#改列名
cmr_exp_dat<-read_exposure_data(filename=cmr,sep=",",snp_col = "SNP",beta_col = "BETA",se_col = "SE",effect_allele_col = "A1",other_allele_col = "A2",eaf_col = "AF1",pval_col = "P")


#可以看一下cmr_exp_dat数据
#View(cmr_exp_dat)

#独立性设置：对cmr_exp_dat数据进行clumped化，堆砌修剪，在一个distance里，连锁不平衡的R方超过多少多少就丢掉（可设置0.001-0.1）,EUR就是欧洲人群参考值,
#要是出问题就进入链接：https://api.opengwas.io，登录之后有一个token，复制下来；回到R，执行命令：
Sys.setenv(OPENGWAS_JWT="eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJmZW5nbHVueXVAb3V0bG9vay5jb20iLCJpYXQiOjE3MzEyMjI4NzgsImV4cCI6MTczMjQzMjQ3OH0.IVHyuVhBple0vW8iRTw-lvUjJvoJkSMlJ5cSkxOy74qrPHPsOhmx_akoFq8-buek2GGN8a9B2z4v5adf1wQgHjvmGS0E4eAJLHmiP2RBwEZ6nkrA2tbCrnlyfT7qQdnsIl1N2f-R57lC2sfQahfmNfku4zBvrrUdy3erBS_EB2ghe0YCcQdUsg3WrQ7Hfv_iBJGb6owAqvG_8Xw-R27xU-XNO8wWwCRfy5amlsFoBeWJnnIjJClygiFZGI1ot0rpG21lcm1oVJTEBTw_yGNpLuaSlI34vcKp0LIZhmvJykp2dc4KyaVCtcVcy41L-JngCVw606dQy_cRnN9qAQaN1g")
cmr_exp_dat_clumped<-clump_data(cmr_exp_dat,clump_kb=10000,clump_r2=0.001,clump_p1 = 1,clump_p2 = 1,pop="EUR")

#计算F值并筛选F值大于10的
cmr_exp_dat_clumped$"F"=cmr_exp_dat_clumped$beta.exposure^2/cmr_exp_dat_clumped$se.exposure^2
cmr_exp_dat_clumped<-cmr_exp_dat_clumped[which(cmr_exp_dat_clumped$"F">10),]

#换工作路径并读取结局样本
setwd("D:/MR/disease")
a<-read.table("GCST90019016_buildGRCh37.tsv",header= T)


#根据SNP号融合结局与暴露，取交集(这里我view完发现我列名叫rsid），可能会比之前少几个snp，这个时候可以找代理SNP，也就是让他强制连锁不平衡，到前面那步把R方改成大于0.8，其实不建议搞，不搞也有好处，我反正没搞了

c <- merge(cmr_exp_dat_clumped,a, by.x = "SNP", by.y = "SNP")

#这个时候就看一下最后的P值，SNP不能与结局因素强相关，只能与暴露因素强相关，只要大于之前设定的P值，都可以留下来

#View(c)

#把c数据写进去工作目录
write.csv(c,"outcome.csv")

#为了方便，进去看暴露的在哪几列，只保留结局的参数，用下面代码删掉就行，然后同样改下名字
write.csv(read.csv("outcome.csv")[, c(1:2, 15:22)], "outcome.csv", row.names = FALSE)
outcome_data<-read_outcome_data(snps=cmr_exp_dat_clumped$SNP,filename="outcome.csv",sep=",",snp_col = "SNP",beta_col = "BETA",se_col = "SE",effect_allele_col = "A1",other_allele_col = "A2",pval_col = "P")
#View(outcome_data)

#View(c)的时候会发现，效应基因和等位基因在结局和暴露中有时候方向不一样，这个时候要做Harmonizaition，再剔除不兼容的SNP（就是不光方向不同，而是完全不同）
dat<-harmonise_data(exposure_dat = cmr_exp_dat_clumped,outcome_dat = outcome_data)
#View(dat)

#这个时候就处理完成了，保存一下dat可以了
write.csv(dat,"dat82.csv")

#五种方法的结果，上面保存过以后可以从这里重新跑
library(TwoSampleMR)
setwd("D:/MR/disease")
dat <- read.csv("dat82.csv")
mr(dat)
#也可以用其他方法,用mr_method_list()查看后更改，例如mr(dat,method_list=c("mr_ivw","mr_weighted_median"))

#调用系统声音响一下，提醒这轮跑完了
system("powershell -c (New-Object Media.SoundPlayer 'C:\\Windows\\Media\\notify.wav').PlaySync();")










#如果是二分类结局变量要把b值转化为OR值
generate_odds_ratios(mr_res = mr(dat))

#散点图
mr_scatter_plot(mr_results = mr(dat),dat)

#异质性检验，每个SNP之间的差异太大就有异质性，就用随机效应，否则固定效应模型
mr_heterogeneity(dat)
mr(dat, method_list = c("mr_ivw_radial"))  # IVW-随机效应

#看异质性里的离群值，要设置大一点，SNP越多越要大
run_mr_presso(dat,NbDistribution = 3000)

#异质性可视化漏斗图，好看放，不好看算了,上宽下窄就对了
mr_funnel_plot(singlesnp_results = mr_singlesnp(dat))

#多效性检测（snp除了和暴露相关以外，还会和别暴露的相关），p必须大于0.05
mr_pleiotropy_test(dat)

#去一法检测稳定性.p要小于0.05,不能跨越0
mr_leaveoneout(dat)
mr_leaveoneout_plot(leaveoneout_results = mr_leaveoneout(dat))

#还有一个统计强度检测，这个简单shiny.cnsgenomics.com/mRnd/,结局样本量，a不用改，K就是结局阳性组，OR就是IVW方法的OR值，R2自己算一下，总和起来，Power要大于0.8

