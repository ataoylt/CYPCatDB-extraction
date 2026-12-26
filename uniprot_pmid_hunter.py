import urllib.request
import urllib.parse
import csv
import io


def fetch_uniprot_pmids():
    print("🚀 正在连接 UniProt 数据库，启动逆向检索...")
    print("🎯 检索目标：植物 (TaxID: 33090) + Cytochrome P450 + 具备关联文献 (PubMed)")

    # 构建精准查询语句
    # 限制条件: 植物界(33090) AND (蛋白名包含 P450 或 基因名包含 CYP)
    query = '(taxonomy_id:33090) AND (protein_name:"cytochrome p450" OR gene:cyp*)'

    # 我们需要的字段: 序列号, 基因名, 物种名, PubMed IDs
    fields = 'accession,gene_names,organism_name,lit_pubmed_id'

    # 使用 stream 接口可以直接下载海量 TSV 数据，不用处理分页
    url = f'https://rest.uniprot.org/uniprotkb/stream?format=tsv&query={urllib.parse.quote(query)}&fields={fields}'

    pmid_set = set()
    protein_count = 0

    try:
        req = urllib.request.Request(url)
        with urllib.request.urlopen(req) as response:
            content = response.read().decode('utf-8')

            # 解析返回的 TSV (Tab 分隔)
            reader = csv.DictReader(io.StringIO(content), delimiter='\t')
            for row in reader:
                protein_count += 1
                pmids = row.get('PubMed ID')
                if pmids:
                    # UniProt 中的一篇蛋白质可能关联多篇文献，用分号隔开
                    for pmid in pmids.split(';'):
                        pmid = pmid.strip()
                        # 简单的合法性检查：确保是纯数字的 PMID
                        if pmid and pmid.isdigit():
                            pmid_set.add(pmid)

        print(f"\n📊 扫描完成！共遍历了 {protein_count} 个植物 P450 蛋白质词条。")
        print(f"✅ 成功提取并去重得到 {len(pmid_set)} 个绝对硬核的 PMID！")

        # 写入 TXT 文件
        output_file = 'uniprot_plant_p450_pmids.txt'
        with open(output_file, 'w') as f:
            for pmid in sorted(pmid_set):
                f.write(f"{pmid}\n")

        print(f"📁 PMID 已保存至 {output_file}")
        print("💡 下一步：你可以拿着这个名单去批量获取这些 PDF 了！")

    except Exception as e:
        print(f"❌ 抓取失败: {e}")


if __name__ == '__main__':
    fetch_uniprot_pmids()