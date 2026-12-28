function [ds1, ds2] = splits()
%SPLITS  Inter-patient division of MIT-BIH used by de Chazal et al.
%(IEEE TBME 2004). Paced records 102, 104, 107, 217 are excluded, as
%recommended by ANSI/AAMI EC57. DS1 is used only to train the source
%code (Huffman table); every reported result is on DS2.
ds1 = {'101','106','108','109','112','114','115','116','118','119','122', ...
       '124','201','203','205','207','208','209','215','220','223','230'};
ds2 = {'100','103','105','111','113','117','121','123','200','202','210', ...
       '212','213','214','219','221','222','228','231','232','233','234'};
end
